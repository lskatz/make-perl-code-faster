#!/usr/bin/env perl

use strict;
use warnings;
use Benchmark ':all';
use Test::More tests => 1;
use Data::Dumper;

my $k = 21; # kmer length

# Create random DNA string
my @DNA   = "";
my @NT    = qw(A C G T);
my $numNts= scalar(@NT);
for(1..300){
  push(@DNA, $NT[int(rand($numNts))]);
}
my $DNA = join("", @DNA);
note "DNA string is:$DNA";
note "DNA length is: ".length($DNA);
note "k is $k";

subtest 'check methods' => sub{
  plan tests => 7;
  my $expected = kmersBySubstr($DNA, $k);

  # Sanity checks to check first and last nt
  # Because of big data.
  #is(substr($$expected[0],0,1), substr($DNA,0,1), "First nt of DNA is first nt of first kmer");
  #is(substr($$expected[-1],-1,1), substr($DNA,-1,1), "Last nt of DNA is last nt of last kmer");

  is_deeply(kmersBySubstr($DNA, $k), $expected, "kmersBySubstr");
  is_deeply(unpackKmers($DNA, $k), $expected, "unpackKmers");
  is_deeply(regexSlidingWindow($DNA, $k), $expected, "regexSlidingWindow");
  is_deeply(kmersByMap($DNA, $k), $expected, "kmersByMap");
  is_deeply(kmersBySplittingAndJoining($DNA, $k), $expected, "kmersBySplittingAndJoining");
  is_deeply(kmersByJoining(\@DNA, $k), $expected, "kmersByJoining");
  is_deeply(kmersByJoiningWithMap(\@DNA, $k), $expected, "kmersByJoiningWithMap");
};

sub kmersBySubstr{
  my($DNA, $k) = @_;
  my %kmer;
  my $numKmers = length($DNA) - $k + 1;
  for(my $i=0; $i < $numKmers; $i++){
    $kmer{substr($DNA, $i, $k)}++;
  }
  return \%kmer;
}

sub kmersBySubstrArray{
  my($DNA, $k) = @_;
  my @kmer;
  my $numKmers = length($DNA) - $k + 1;
  for(my $i=0; $i < $numKmers; $i++){
    push(@kmer,
      substr($DNA, $i, $k)
    );
  }
  return \@kmer;
}

sub unpackKmers{
    my ($DNA, $k) = @_;

    my %kmers;
    my $template = "(A$k)*";
    for(my $startIdx=0; $startIdx<$k; $startIdx++){
      my $thisDna = substr($DNA, $startIdx);
      for my $kmer (unpack($template, $thisDna)){
        next if(length($kmer) != $k);
        $kmers{$kmer}++;
      }
    }
    return \%kmers;
}

sub regexSlidingWindow{
  my($DNA, $k) = @_;
  my %kmer;

  my $re = qr/(?=(.{$k}))/;
  while($DNA =~ /$re/g){
    $kmer{$1}++;
  }
  return \%kmer;
}


sub kmersByJoiningWithMap{
  my($DNAARR, $k) = @_;

  my $numKmers = scalar(@$DNAARR) - $k + 1;

  my %kmer;
  map{
    $kmer{ join("", @$DNAARR[$_..$_+$k-1]) }++;
  } (1..$numKmers-1);

  return \%kmer;
}

sub kmersByJoining{
  my($DNAARR, $k) = @_;

  my %kmer;
  my $numKmers = scalar(@$DNAARR) - $k + 1;
  for(my $i=1; $i < $numKmers; $i++){
    $kmer{ join("", @$DNAARR[$i..$i+$k-1]) }++;
  }
  return \%kmer;
}

sub kmersBySplittingAndJoining{
  my($DNA, $k) = @_;

  my %kmer;
  my @nt = split(//, $DNA);
  my $numKmers = length($DNA) - $k + 1;
  for(my $i=0; $i < $numKmers; $i++){
    $kmer{ join("", @nt[$i..$i+$k-1]) }++;
  }
  return \%kmer;
}

sub kmersByMap{
  my($DNA, $k) = @_;

  my $numKmers = length($DNA) - $k + 1;
  my %kmer;
  map{
    $kmer{substr($DNA, $_, $k)}++;
  } (0..$numKmers-1);

  return \%kmer;
}

printf("Running with Perl %s on %s\n%s\n", $^V, $^O, '-' x 80);
cmpthese(1e4, {
        'kmersBySubstr'              => sub { kmersBySubstr($DNA, $k) },
        'kmersBySubstrArray'         => sub { kmersBySubstrArray($DNA, $k) },
        'unpackKmers'                => sub { unpackKmers($DNA, $k) },
        'regexSlidingWindow'         => sub { regexSlidingWindow($DNA,$k) },
        'kmersByMap'                 => sub { kmersByMap($DNA, $k) },
        'kmersBySplittingAndJoining' => sub { kmersBySplittingAndJoining($DNA, $k) },
        'kmersByJoining'             => sub { kmersByJoining(\@DNA, $k) },
        'kmersByJoiningWithMap'      => sub { kmersByJoiningWithMap(\@DNA, $k) },
    }
);

__END__

