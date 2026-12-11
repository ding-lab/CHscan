#!/usr/bin/perl
### filter the rcwrapper readcount summary (<run>.vaf.summary.tsv) of CH hotspots
### keep sites with VAF (last column, percent) > min vaf and variant reads (second last column) >= min reads
### usage: perl hotspot_vaf_filter.pl <vaf.summary.tsv> <output> [min vaf in percent, default 5] [min variant reads, default 2]

use strict;
use warnings;
die "usage: perl $0 <vaf.summary.tsv> <output> [min vaf percent] [min variant reads]\n" unless (@ARGV >= 2 && @ARGV <= 4);

my ($f_in, $f_out, $min_vaf, $min_reads) = @ARGV;
$min_vaf   = 5 unless defined $min_vaf;
$min_reads = 2 unless defined $min_reads;

my $num = qr/^-?\d+(?:\.\d+)?$/;

open(my $IN,  "<", $f_in) or die "Cannot open $f_in: $!\n";
open(my $OUT, ">", $f_out) or die "Cannot write $f_out: $!\n";
while (my $l = <$IN>) {
  chomp $l;
  if ($l =~ /^Sample/) { print $OUT $l, "\n"; next; }
  my @t = split("\t", $l);
  next if @t < 2;
  next unless ($t[-1] =~ $num && $t[-2] =~ $num);   # NA
  if ($t[-1] > $min_vaf && $t[-2] >= $min_reads) { print $OUT $l, "\n"; }
}
close $IN; close $OUT;
