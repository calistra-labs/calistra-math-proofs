use Math::BigRat;
use strict;
use warnings;
my ($pt,$lt,$ct)=@ARGV;
my %ledger;
open my $fh,"<",$lt or die $!;
while (<$fh>) {
  if (/Gr\((\d+),(\d+)\) N=(\d+) \(d=(\d+)\) \| exact=(\d+)\/(\d+)/) {
    $ledger{"$2,$1,$3"} = "$5/$6";
  }
}
open my $ch,"<",$ct or die $!;
my %submission;
while (<$ch>) {
  my ($m,$n,$N,$category)=split /,/;
  next unless $category eq "EXACT_DUAL_RANK_100PCT";
  /DualRankSubSimplex\((\d+\/\d+)\)/ or die "missing fraction";
  $submission{"$m,$n,$N"}=$1;
}
open my $ph,"<",$pt or die $!;
my $nrows=0;
while (<$ph>) {
  next unless /\\mathrm\{Gr\}\((\d+),\s*(\d+)\)\$\s*\|\s*(\d+)\s*\|\s*(\d+)\s*\|.*?\*\*\$(\d+\/\d+)\$\*\*.*?\x60(\d+\/\d+)\x60\s*\(\x60[\d.]+\x60\)\s*\|\s*\x60(\d+\/\d+)\x60/;
  my ($n,$m,$N,$d,$q,$simplex,$gap)=($1,$2,$3,$4,$5,$6,$7);
  my $id="$m,$n,$N";
  my $expect=Math::BigRat->new($n)-Math::BigRat->new($d)/(($N-1)**2);
  my $s=Math::BigRat->new($N*$n*($m-$n))/($m*($N-1));
  die "table mismatch at $id" unless $d==$N*$n-$m && $d>0 && $d<$n && $expect->bstr eq $q && $ledger{$id} eq $q && $submission{$id} eq $q && $s->bstr eq $simplex && ($s-$expect)->bstr eq $gap && $s>$expect;
  ++$nrows;
}
die "expected 13 rows, found $nrows" unless $nrows==13 && keys(%ledger)==13 && keys(%submission)==13;
print "$nrows/13 exact optima and strict gaps matched the theorem, ledger and submission.\n";
