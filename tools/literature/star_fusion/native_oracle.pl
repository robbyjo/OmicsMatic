#!/usr/bin/env perl
# Reference driver for the unmodified FusionEM.pm in the STAR-Fusion 1.10.1 release.
use strict;
use warnings;
use FusionEM;
use DelimParser;

my ($table) = @ARGV;
open(my $fh, "<", $table) or die "Cannot open $table: $!";
my $reader = new DelimParser::Reader($fh, "\t");
my $model = new FusionEM();
my @keys;
while (my $row = $reader->get_row()) {
    my $key = join("::", @{$row}{'#FusionName', qw(LeftGene LeftBreakpoint RightGene RightBreakpoint)});
    my @j = $row->{JunctionReads} eq "." ? () : split(/,/, $row->{JunctionReads});
    my @s = $row->{SpanningFrags} eq "." ? () : split(/,/, $row->{SpanningFrags});
    s|/[12]$|| for @j;
    $model->add_fusion_transcript($key, \@j, \@s);
    push @keys, $key;
}
close $fh;
$model->run();
print "isoform\test_J\test_S\n";
foreach my $key (@keys) {
    my ($junction, $spanning) = $model->get_fusion_estimated_J_S($key);
    printf "%s\t%.2f\t%.2f\n", $key, $junction, $spanning;
}
