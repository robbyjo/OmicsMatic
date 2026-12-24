#!/usr/bin/env perl
# SPDX-License-Identifier: GPL-3.0-or-later
# Offline comparison only. Run in the directory holding the release-specific Perl
# modules. Supply one JSON request on stdin. No VEP annotation or cache access.
use strict;
use warnings;
use JSON::PP qw(decode_json encode_json);
use Digest::SHA qw(sha256_hex);

# SHA-256 of original bytes, in Config, Constants, OutputFactory order.
my %pins = (
    87 => [qw(
        5a6f6d020175959ae8d82e81e67c7a6a668358c2805c8c71129a74f75db1dc60
        6d0aaae214c1092eb4f318a473ff4eb6115be8b2106fc00e3d8011c184a29a23
        d7ebc9b226cc3fb4b9158d72f1cd772cf12a3697fa3f618b7fb2c22113f4c8a8
    )],
    101 => [qw(
        9a82032ef16afc74e305ef622518f0f08f62309b41346bc55a1c58117854a7be
        74f820abeb91e623e0e4c9783f596b4d786f7cb41b5e74c48c935c62bc6dde23
        d76b81f9bdf357bc7130352f765295bf277a1a1d374d8cc8b87401b17b3c61a2
    )],
    105 => [qw(
        f91886526525980dfb462024fdf3748cb849477368ee6ccd933ae9e7c472b787
        1243a817526c90c415e9b6237f2023f3ba7ded0870b465b8f011fc57fcd9cd3f
        6bee7bd0e086adb653ec76092e28ed24b5aa4b36d61edbad011eb793651e0e91
    )],
    106 => [qw(
        d42fd51d14fde7a8205323b4cd554eb32d1a0bb3dd420b23b844d09a315252cf
        1243a817526c90c415e9b6237f2023f3ba7ded0870b465b8f011fc57fcd9cd3f
        3340fb5e4145f11aecad020dd6dea8a2ccebd26bfcca00df99fa984a5260715f
    )],
    107 => [qw(
        a3ffaf4d4b6d7b2285b10a5708dd356ec02e3648bcfaf4de7dab5beafae31fa2
        1243a817526c90c415e9b6237f2023f3ba7ded0870b465b8f011fc57fcd9cd3f
        5e70507d0dc46e148a3ca548568287290bd624970b70c873e9e0ed930da48054
    )],
    108 => [qw(
        a3ffaf4d4b6d7b2285b10a5708dd356ec02e3648bcfaf4de7dab5beafae31fa2
        2a674aa3ee0168a3950ed44854296facea9593c45b8039657e3604226f6ad313
        5e70507d0dc46e148a3ca548568287290bd624970b70c873e9e0ed930da48054
    )],
    109 => [qw(
        bf7aa92746bd76144a55d58057db17993517a1e63a58639aa7f6d68785931232
        d7df6f64e859a386fe7a03caee5d080b45fa807f1f11b4b696944b83a06d44ac
        121e5d83fb15304227efb8a6a3438deb655d1fa432c082bbb55949d4b167a910
    )],
    111 => [qw(
        6fd127de8686c9fe2e829fbebaa75fb2992b94763cc4b30e2a72be6758ffb60d
        d56d4d5fce5567a0edc1bd2776065a13fb44ff992ea3b658d77be286a04f0986
        4a69ea827be3f2a276bcb9d21743fa9b09b4f2818485465cf366fcd61884a36b
    )],
    115 => [qw(
        62792e1e8b441190d2d2a7377c08693150fe45c1ee9217371c8059029300ac8f
        98021460cfada22118c6d6b7865bbed3b25c501ca484ba2399380662f1012051
        74c4298912b1f9180337604e69c2ddd40189a0e4ba807447d0c6a316a0be22f4
    )],
);

sub read_pin {
    my ($name, $pin) = @_;
    open my $fh, '<:raw', $name or do {
        print STDERR "SKIP3. Restore $name in the reference directory ($!).\n";
        exit 3;
    };
    local $/;
    my $text = <$fh>;
    close $fh or die "Cannot close $name: $!";
    die "Restore the original bytes of $name (SHA-256 $pin)\n" unless sha256_hex($text) eq $pin;
    return $text;
}

# Stand-ins expose the attributes consumed by the original selectors. No
# ordering or comparisons between candidates are implemented in these objects.
{
    package TestAttribute;
    sub code  { $_[0][0] }
    sub value { $_[0][1] }
}
{
    package TestConsequence;
    sub SO_term { $_[0][0] }
    sub rank    { $_[0][1] }
}
{
    package TestTranscript;
    sub is_canonical { $_[0]{canonical} }
    sub biotype      { $_[0]{biotype} }
    sub translation  { $_[0]{biotype} eq 'protein_coding' }
    sub length       { $_[0]{length} }
    # Only the length of this placeholder string is read by OutputFactory.
    sub translateable_seq { 'x' x $_[0]{length} }
    sub get_all_Attributes {
        my ($self, $filter) = @_;
        return [grep { !defined($filter) || $_->code eq $filter } @{$self->{attrs}}];
    }
}
{
    package TestOverlap;
    sub feature                     { $_[0]{transcript} }
    sub transcript                  { $_[0]{transcript} }
    sub get_all_OverlapConsequences { $_[0]{consequences} }
    sub variation_feature_seq       { $_[0]{allele} }
}
{
    package Bio::EnsEMBL::Variation::BaseTranscriptVariationAllele;
    our @ISA = ('TestOverlap');
}

my %SO_RANKS;
sub load_selectors {
    my ($release) = @_;
    die "Use a release pinned in reference.pl\n" unless exists $pins{$release};
    my @files = qw(Config Constants OutputFactory);
    my ($config, $constants, $factory) =
        map { read_pin("$release-$files[$_].pm", $pins{$release}[$_]) } 0..2;

    # Interpret only the declarative data used by these functions. Config
    # repeats pick_order under allowed options, sometimes in a different order.
    my ($order) = $config =~ /our %DEFAULTS\s*=\s*\(.*?\bpick_order\s*=>\s*\[qw\(([^)]+)\)/s;
    die "Cannot find default pick order\n" unless defined $order;
    while ($constants =~ /OverlapConsequence->new_fast\(\{(.*?)\}\s*\)/sg) {
        my $definition = $1;
        my ($term) = $definition =~ /'SO_term'\s*=>\s*'([^']+)'/;
        my ($rank) = $definition =~ /'rank'\s*=>\s*'?(\d+)/;
        die "Invalid consequence definition\n" unless defined $term && defined $rank && !exists $SO_RANKS{$term};
        $SO_RANKS{$term} = 0 + $rank;
    }
    my %expected = (87 => 35, 101 => 37, 105 => 40, 106 => 40, 107 => 40,
                    108 => 40, 109 => 40, 111 => 41, 115 => 41);
    die "Incomplete rank map\n" unless keys(%SO_RANKS) == $expected{$release};

    # Compile only complete, unmodified functions from the exact pinned
    # module. The source string never incorporates any request fields.
    my @methods;
    for my $name (qw(filter_VariationFeatureOverlapAlleles
                     pick_worst_VariationFeatureOverlapAllele
                     pick_VariationFeatureOverlapAllele_per_gene)) {
        my @matches = $factory =~ /^(sub \Q$name\E \{.*?^\})/msg;
        die "Cannot isolate $name\n" unless @matches == 1;
        push @methods, $matches[0];
    }
    my $source = join("\n", @methods, '1;');
    eval $source or die "Failed to load verified selectors: $@";
    return [split ' ', $order];
}

sub present { defined $_[0] && $_[0] ne '' && $_[0] ne '-' && $_[0] ne '.' }

sub overlap {
    my ($row, $index, $use_length) = @_;
    die "Expected an annotation object\n" unless ref($row) eq 'HASH';
    my @consequences;
    for my $term (split /&/, $row->{Consequence} // '') {
        die "Unknown SO term $term for this release\n" unless exists $SO_RANKS{$term};
        push @consequences, bless([$term, $SO_RANKS{$term}], 'TestConsequence');
    }
    # A fixture's ALLELE_NUM uniquely identifies the alternate allele. Use
    # that token instead of the possibly trimmed CSQ representation.
    my $object = {index => $index, allele => $row->{ALLELE_NUM}, consequences => \@consequences};
    return bless($object, 'TestOverlap') unless ($row->{Feature_type} // '') eq 'Transcript';

    my @attrs;
    for my $code (qw(MANE_Select MANE_Plus_Clinical)) {
        my $value = $row->{uc $code};
        push @attrs, bless([$code, $value], 'TestAttribute') if present($value);
    }
    if (present($row->{TSL})) {
        push @attrs, bless(['TSL', 'tsl' . $row->{TSL}], 'TestAttribute');
    }
    if (present($row->{APPRIS})) {
        my $appris = $row->{APPRIS};
        $appris =~ s/^P(?=\d)/principal/;
        $appris =~ s/^A(?=\d)/alternative/;
        push @attrs, bless(['appris', $appris], 'TestAttribute');
    }
    my $n = $use_length ? $row->{PICK_LENGTH} : 0;
    die "Supply PICK_LENGTH in bases for transcript $index\n"
        unless defined $n && $n =~ /\A\d+\z/ && $n <= 10_000_000 && (!$use_length || $n > 0);
    my $tr = bless {
        _gene_stable_id => $row->{Gene},
        canonical => ($row->{CANONICAL} // '') eq 'YES',
        biotype => $row->{BIOTYPE} // '',
        length => 0 + $n, attrs => \@attrs,
    }, 'TestTranscript';
    $tr->{_source_cache} = $row->{SOURCE} if present($row->{SOURCE});
    $tr->{_ccds} = $row->{CCDS} if present($row->{CCDS});
    $object->{transcript} = $tr;
    return bless($object, 'Bio::EnsEMBL::Variation::BaseTranscriptVariationAllele');
}

sub compare {
    my ($request) = @_;
    my $defaults = load_selectors($request->{release});
    my $mode = $request->{mode} // '';
    die "Unsupported grouping mode\n" unless $mode =~ /\A(?:pick|pick_allele|per_gene|pick_allele_gene)\z/;
    my $order = $request->{order} // $defaults;
    my %valid = map { $_ => 1 } @$defaults;
    die "Invalid pick_order for this release\n"
        unless ref($order) eq 'ARRAY' && @$order && !grep { !$valid{$_} } @$order;
    my $use_length = grep { $_ eq 'length' } @$order;
    my $selector = bless {$mode => 1, pick_order => $order}, 'main';
    my @result;
    die "Expected an array of rows\n" unless ref($request->{rows}) eq 'ARRAY';
    for my $row (@{$request->{rows}}) {
        die "Expected an array of annotations\n" unless ref($row) eq 'ARRAY';
        my @annotations = map { overlap($row->[$_], $_ + 1, $use_length) } 0..$#$row;
        my $picked = $selector->filter_VariationFeatureOverlapAlleles(\@annotations);
        # Gene and allele hashes do not define inter-group output order.
        push @result, [sort {$a <=> $b} map { $_->{index} } @$picked];
    }
    return \@result;
}

binmode STDIN, ':raw';
binmode STDOUT, ':raw';
my $result = eval { local $/; compare(decode_json(<STDIN>)) };
if ($@) {
    print STDERR "FAIL2. $@";
    exit 2;
}
print encode_json($result), "\n";
