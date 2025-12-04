#!/usr/bin/env perl
use strict;
use warnings;
use Benchmark ':all';
use Test::More 'no_plan';
use Math::BigFloat;
use Data::Dumper;

# Scores 0 through 40
my @phred_scores = 0..40;
# These are the character representations
my @phred_chr = map { chr($_ + 33) } @phred_scores;

# Make 10000 random scores of a read length 250
my $random_scores = generate_random_scores(10000,250);
my $exp_averages = generate_expected_averages($random_scores);

sub generate_random_scores {
    my ($num_reads, $read_length) = @_;
    my @random_scores = ();
    # Give one read with 0 score and one read with 40 score
    push @random_scores, chr(33) x $read_length;
    push @random_scores, chr(73) x $read_length;
    return \@random_scores;
    for (1..$num_reads) {
        push @random_scores, 
            join('', map { $phred_chr[int(rand(@phred_chr))] } 1..$read_length);
    }
}
sub generate_expected_averages {
    my ($random_scores) = @_;
    my @exp_averages = ();
    for my $phred_string (@$random_scores) {
        my $average = average_phred($phred_string);
        push(@exp_averages, $average);
    }
    return \@exp_averages;
}

# this is probably the slowest way but it clearly shows the logic
# and so this is what we are using for the expected values.
sub average_phred {
    my $phred_string = shift;
    my $total_score = Math::BigFloat->new(0);
    my $length = length($phred_string);
    
    for my $char (split //, $phred_string) {
        my $score = ord($char) - 33;  # Convert character to Phred score
        my $p = 10 ** ($score / -10);  # Convert Phred score to probability
        $total_score->badd($p);
    }
    my $average = $total_score / $length;
    return $average;
}

sub average_phred_lookups{
    my $phred_string = shift;
    my $total_score = Math::BigFloat->new(0);
    my $length = length($phred_string);

    my @lookup = map { 10 ** (($_ / -10)) } 0..40;
    for my $char (split //, $phred_string) {
        my $score = ord($char) - 33;  # Convert character to Phred score
        $total_score->badd($lookup[$score]);
    }
    my $average = $total_score / $length;
    return $average;    
}

sub average_phred_lookups_map{
    my $phred_string = shift;
    my $length = length($phred_string);

    my @lookup = map { 10 ** (($_ / -10)) } 0..40;
    my @scores = map { $lookup[ord($_) - 33] } split //, $phred_string;
    my $total_score = Math::BigFloat->new(0);
    $total_score->badd($_) for @scores;

    my $average = $total_score / $length;
    return $average;    
}

# test the reads with 0....0 and 40....40 scores with each function
is(average_phred($$random_scores[0]), 1, 'First read should have a Phred average of 1 (all 0 scores)');
is(average_phred($$random_scores[1]), 0.0001, 'Second read should have a Phred average of 0.0001 (all 40 scores)');
is(average_phred_lookups($$random_scores[0]), 1, 'First read should have a Phred average of 1 (all 0 scores) using lookups');
is(average_phred_lookups($$random_scores[1]), 0.0001, 'Second read should have a Phred average of 0.0001 (all 40 scores) using lookups');
is(average_phred_lookups_map($$random_scores[0]), 1, 'First read should have a Phred average of 1 (all 0 scores) using lookups and map');
is(average_phred_lookups_map($$random_scores[1]), 0.0001, 'Second read should have a Phred average of 0.0001 (all 40 scores) using lookups and map');

# benchmark the methods
cmpthese(300, {
    'average_phred' => sub {
        for my $phred_string (@$random_scores) {
            average_phred($phred_string);
        }
    },
    'average_phred_lookups' => sub {
        for my $phred_string (@$random_scores) {
            average_phred_lookups($phred_string);
        }
    },
    'average_phred_lookups_map' => sub {
        for my $phred_string (@$random_scores) {
            average_phred_lookups_map($phred_string);
        }
    },
});
