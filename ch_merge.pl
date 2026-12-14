#!/usr/bin/perl
### merge the CH mutations called by Mutect2 (<prefix>.cut.vaf.tsv of ch_maf_filter.pl) and the CH hotspots
### passing the cutoffs (output of hotspot_vaf_filter.pl) into one table, one row per sample and variant
### usage: perl ch_merge.pl <ch mutations .cut.vaf.tsv> <filtered hotspot tsv> <output> [hotspot maf]
### output columns:
###   Sample Source Hugo_Symbol Chromosome Start_Position End_Position Reference_Allele Variant_Allele
###   Variant_Classification HGVSp_Short Depth Ref_Count Var_Count VAF
###   Source: mutect2, hotspot, or mutect2;hotspot (same sample, position and alleles in both tables;
###           the read counts are then the Mutect2 ones)
###   VAF:    fraction (the hotspot table has percent)
###   hotspot rows: the readcount table has no annotation. With a hotspot maf (no header; col1 gene, col5 chr,
###           col6 start, col9 variant classification, col11 ref, col13 alt, col37 protein change) the gene and
###           the protein change are taken from it (matched by chr, start, ref, alt). If its classification is NA,
###           the class is derived from the protein change and the alleles:
###             ...fs -> Frame_Shift_Ins / Frame_Shift_Del, ...* -> Nonsense_Mutation, e<exon>+/-<n> -> Splice_Site,
###             p.<aa><pos><aa> -> Missense_Mutation, anything else -> Hotspot
###           A protein change written without "p." (R882G) gets the prefix.
###           Without the maf (or for a site not in it): Hugo_Symbol NA, class Hotspot, HGVSp_Short NA

use strict;
use warnings;
die "usage: perl $0 <ch mutations .cut.vaf.tsv> <filtered hotspot tsv> <output> [hotspot maf]\n" unless (@ARGV == 3 || @ARGV == 4);

my ($f_mut, $f_hot, $f_out, $f_hsmaf) = @ARGV;
my $num = qr/^-?\d+(?:\.\d+)?$/;

# read a table with a header line; returns (rows as hash refs)
sub read_table {
  my ($f, @need) = @_;
  open(my $IN, "<", $f) or die "Cannot open $f: $!\n";
  my $h = <$IN>;
  die "ERROR: empty file: $f\n" unless defined $h;
  chomp $h; $h =~ s/\r$//;
  my @head = split("\t", $h, -1);
  my %has = map { $_ => 1 } @head;
  foreach my $c (@need) { die "ERROR: column $c not found in $f\n" unless $has{$c}; }
  my @rows = ();
  while (my $l = <$IN>) {
    chomp $l; $l =~ s/\r$//;
    next if $l =~ /^\s*$/;
    my @t = split("\t", $l, -1);
    my %r = map { $head[$_] => (defined $t[$_] ? $t[$_] : "") } 0 .. $#head;
    push @rows, \%r;
  }
  close $IN;
  return @rows;
}

my @mut = read_table($f_mut, qw(Hugo_Symbol Chromosome Start_Position Variant_Classification Reference_Allele
                                Tumor_Seq_Allele2 Tumor_Sample_Barcode HGVSp_Short t_depth t_ref_count t_alt_count t_vaf));
my @hot = read_table($f_hot, qw(Sample Chr Start End Reference Variant Depth_T Depth_Ref_T Depth_Var_T Vaf_T
                                Depth_N Depth_Ref_N Depth_Var_N Vaf_N));

# annotation of the hotspots: chr, start, ref, alt -> [gene, class, protein change]
my %anno = ();
if (defined $f_hsmaf && $f_hsmaf ne "") {
  open(my $HS, "<", $f_hsmaf) or die "Cannot open $f_hsmaf: $!\n";
  while (my $l = <$HS>) {
    chomp $l; $l =~ s/\r$//;
    next if ($l =~ /^#/ || $l =~ /^Hugo_Symbol/ || $l =~ /^\s*$/);
    my @t = split("\t", $l, -1);
    next if @t < 37;
    my ($gene, $chr, $start, $class, $ref, $alt, $prot) = @t[0, 4, 5, 8, 10, 12, 36];
    $prot = "p.$prot" if $prot =~ /^[A-Z]\d+(?:[A-Z]|\*|fs)/;   # R882G -> p.R882G, as in the other rows
    if (!defined $class || $class eq "" || $class eq "NA") {
      if    ($prot =~ /fs/)                            { $class = ($ref eq "-") ? "Frame_Shift_Ins" : "Frame_Shift_Del"; }
      elsif ($prot =~ /\*$/)                           { $class = "Nonsense_Mutation"; }
      elsif ($prot =~ /^e\d+[+-]\d+$/)                 { $class = "Splice_Site"; }
      elsif ($prot =~ /^(?:p\.)?[A-Z]\d+[A-Z]$/)       { $class = "Missense_Mutation"; }
      else                                             { $class = "Hotspot"; }
    }
    $anno{join("\t", $chr, $start, $ref, $alt)} = [$gene, $class, ($prot eq "" ? "NA" : $prot)];
  }
  close $HS;
}

my @out = ();
my %row_of = ();   # sample, chr, start, ref, alt -> row
foreach my $r (@mut) {
  my ($ref, $alt, $start) = ($r->{Reference_Allele}, $r->{Tumor_Seq_Allele2}, $r->{Start_Position});
  my $end = ($ref eq "-") ? $start + 1 : $start + length($ref) - 1;
  my $o = [$r->{Tumor_Sample_Barcode}, "mutect2", $r->{Hugo_Symbol}, $r->{Chromosome}, $start, $end, $ref, $alt,
           $r->{Variant_Classification}, $r->{HGVSp_Short}, $r->{t_depth}, $r->{t_ref_count}, $r->{t_alt_count}, $r->{t_vaf}];
  push @out, $o;
  $row_of{join("\t", $r->{Tumor_Sample_Barcode}, $r->{Chromosome}, $start, $ref, $alt)} = $o;
}

my ($n_hot, $n_both) = (0, 0);
foreach my $r (@hot) {
  my $key = join("\t", $r->{Sample}, $r->{Chr}, $r->{Start}, $r->{Reference}, $r->{Variant});
  if (defined $row_of{$key}) { $row_of{$key}->[1] = "mutect2;hotspot"; $n_both++; next; }
  # the bams are read as the normal sample by rcwrapper; use the tumor columns only if they hold numbers
  my $s = ($r->{Depth_Var_T} =~ $num && $r->{Vaf_T} =~ $num) ? "T" : "N";
  my $vaf = ($r->{"Vaf_$s"} =~ $num) ? $r->{"Vaf_$s"} / 100 : "NA";
  my $a = $anno{join("\t", $r->{Chr}, $r->{Start}, $r->{Reference}, $r->{Variant})} || ["NA", "Hotspot", "NA"];
  push @out, [$r->{Sample}, "hotspot", $a->[0], $r->{Chr}, $r->{Start}, $r->{End}, $r->{Reference}, $r->{Variant},
              $a->[1], $a->[2], $r->{"Depth_$s"}, $r->{"Depth_Ref_$s"}, $r->{"Depth_Var_$s"}, $vaf];
  $n_hot++;
}

open(my $OUT, ">", $f_out) or die "Cannot write $f_out: $!\n";
print $OUT join("\t", qw(Sample Source Hugo_Symbol Chromosome Start_Position End_Position Reference_Allele Variant_Allele
                         Variant_Classification HGVSp_Short Depth Ref_Count Var_Count VAF)), "\n";
foreach my $o (@out) { print $OUT join("\t", @$o), "\n"; }
close $OUT;

print scalar(@mut), " Mutect2 CH mutations, ", scalar(@hot), " hotspots ($n_both also called by Mutect2), ",
      scalar(@out), " rows -> $f_out\n";
