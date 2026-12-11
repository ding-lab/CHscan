#!/usr/bin/perl
### keep non-silent mutations in CH genes from a (merged) maf, and make a short table with VAF
### usage: perl ch_maf_filter.pl <maf> <ch gene list> <output prefix>
### output:
###   <prefix>              maf lines of CH genes, silent removed, one header
###   <prefix>.cut.tsv      selected columns
###   <prefix>.cut.vaf.tsv  selected columns + t_vaf

use strict;
use warnings;
die "usage: perl $0 <maf> <ch gene list> <output prefix>\n" unless @ARGV == 3;

my ($f_maf, $f_ch, $prefix) = @ARGV;

my %chgene;
open(my $CH, "<", $f_ch) or die "Cannot open $f_ch: $!\n";
while (my $l = <$CH>) {
  chomp $l;
  $l =~ s/\s+$//;
  next if $l eq "";
  $chgene{$l} = 1;
}
close $CH;

# columns (0-based) of the maf kept in the short table
# Hugo_Symbol Chromosome Start_Position Variant_Classification Reference_Allele Tumor_Seq_Allele2
# Tumor_Sample_Barcode HGVSp_Short t_depth t_ref_count t_alt_count
my @cols = (0, 4, 5, 8, 10, 12, 15, 36, 39, 40, 41);

open(my $IN,  "<", $f_maf) or die "Cannot open $f_maf: $!\n";
open(my $OUT, ">", $prefix) or die "Cannot write $prefix: $!\n";
open(my $CUT, ">", "$prefix.cut.tsv") or die "Cannot write $prefix.cut.tsv: $!\n";
open(my $VAF, ">", "$prefix.cut.vaf.tsv") or die "Cannot write $prefix.cut.vaf.tsv: $!\n";

my $write_header = 1;
while (my $l = <$IN>) {
  chomp $l;
  next if $l =~ /^#/;
  my @t = split("\t", $l, -1);
  my $is_header = ($l =~ /^Hugo/) ? 1 : 0;
  if ($is_header) {
    next unless $write_header;   # merged maf may repeat the header
    $write_header = 0;
  }
  else {
    next unless (defined $chgene{$t[0]} && defined $t[8] && $t[8] ne "Silent");
  }

  print $OUT $l, "\n";

  my @c = map { defined $t[$_] ? $t[$_] : "" } @cols;
  $c[6] =~ s/_T$// unless $is_header;
  my $cut = join("\t", @c);
  print $CUT $cut, "\n";

  if ($is_header) { print $VAF $cut, "\tt_vaf\n"; }
  else {
    my ($dep, $alt) = ($c[8], $c[10]);
    my $vaf = ($dep =~ /^\d+(?:\.\d+)?$/ && $dep > 0 && $alt =~ /^\d+(?:\.\d+)?$/) ? $alt / $dep : "NA";
    print $VAF $cut, "\t", $vaf, "\n";
  }
}

close $IN; close $OUT; close $CUT; close $VAF;
