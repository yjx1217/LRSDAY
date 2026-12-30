#!/usr/bin/env perl

use strict;
use warnings;
use Getopt::Long;

my ($genome, $gff, $output, $report);

GetOptions(
    'genome=s' => \$genome,
    'gff=s'    => \$gff,
    'output=s' => \$output,
    'report=s' => \$report,
) or die "Invalid arguments\n";

for my $required ($genome, $gff, $output, $report) {
    defined $required && length $required
        or die "--genome, --gff, --output, and --report are required\n";
}

my %reference = read_fasta($genome);
my (
    @records,
    %transcript_gene,
    %cds_by_transcript,
    %preexisting_transcript_reason,
    %preexisting_gene_reason,
);

open my $gff_in, '<', $gff or die "Cannot read $gff: $!\n";
my $in_fasta = 0;
while (my $line = <$gff_in>) {
    if ($in_fasta || $line =~ /^#/) {
        $in_fasta = 1 if $line =~ /^##FASTA\s*$/;
        push @records, { raw => $line };
        next;
    }
    if ($line =~ /^\s*$/) {
        push @records, { raw => $line };
        next;
    }

    chomp $line;
    my @field = split /\t/, $line, 9;
    @field == 9 or die "Malformed GFF3 record in $gff: $line\n";
    my %attribute = parse_attributes($field[8]);
    my $record = {
        field     => \@field,
        attribute => \%attribute,
    };
    push @records, $record;

    if ($field[2] eq 'gene' || $field[2] eq 'pseudogene') {
        my $id = $attribute{ID} // die "Gene record lacks ID in $gff: $line\n";
        my $reason = pseudogene_reason($field[2], \%attribute);
        $preexisting_gene_reason{$id} = $reason if defined $reason;
    }
    elsif ($field[2] eq 'mRNA' || $field[2] eq 'transcript' ||
           $field[2] eq 'pseudogenic_transcript') {
        my $id = $attribute{ID} // die "Transcript record lacks ID in $gff: $line\n";
        my $parent = $attribute{Parent} // die "Transcript $id lacks Parent in $gff\n";
        my @parents = split /,/, $parent;
        @parents == 1 or die "Transcript $id has multiple parent genes in $gff\n";
        $transcript_gene{$id} = $parents[0];
        my $reason = pseudogene_reason($field[2], \%attribute);
        $preexisting_transcript_reason{$id} = $reason if defined $reason;
    }
    elsif ($field[2] eq 'CDS') {
        my $parent = $attribute{Parent} // die "CDS record lacks Parent in $gff: $line\n";
        for my $transcript_id (split /,/, $parent) {
            push @{ $cds_by_transcript{$transcript_id} }, {
                seqid  => $field[0],
                start  => $field[3],
                end    => $field[4],
                strand => $field[6],
            };
        }
    }
}
close $gff_in;

my (%transcript_reason, %gene_reason);
for my $gene_id (keys %preexisting_gene_reason) {
    $gene_reason{$gene_id}{ $preexisting_gene_reason{$gene_id} } = 1;
}
for my $transcript_id (keys %transcript_gene) {
    my $gene_id = $transcript_gene{$transcript_id};
    my $reason = $preexisting_transcript_reason{$transcript_id}
        // $preexisting_gene_reason{$gene_id};
    next unless defined $reason;
    $transcript_reason{$transcript_id} = [$reason];
    $gene_reason{$gene_id}{$reason} = 1;
}
for my $transcript_id (sort keys %cds_by_transcript) {
    my $gene_id = $transcript_gene{$transcript_id}
        // die "CDS parent $transcript_id has no matching transcript in $gff\n";
    my $cds = assemble_cds($transcript_id, $cds_by_transcript{$transcript_id}, \%reference);
    my @reason = test_cds($cds);
    next unless @reason;

    my %reason = map { $_ => 1 } (
        @{ $transcript_reason{$transcript_id} // [] },
        @reason,
    );
    $transcript_reason{$transcript_id} = [sort keys %reason];
    $gene_reason{$gene_id}{$_} = 1 for @reason;
}

open my $report_out, '>', $report or die "Cannot write $report: $!\n";
for my $transcript_id (sort keys %transcript_reason) {
    my $gene_id = $transcript_gene{$transcript_id};
    print {$report_out} join(
        "\t",
        "$gene_id|$transcript_id",
        join(',', @{ $transcript_reason{$transcript_id} }),
    ), "\n";
}
close $report_out;

open my $gff_out, '>', $output or die "Cannot write $output: $!\n";
for my $record (@records) {
    if (exists $record->{raw}) {
        print {$gff_out} $record->{raw};
        next;
    }

    my @field = @{ $record->{field} };
    my %attribute = %{ $record->{attribute} };
    if (($field[2] eq 'gene' || $field[2] eq 'pseudogene') &&
        defined $attribute{ID} && $gene_reason{$attribute{ID}}) {
        $field[2] = 'pseudogene';
        $field[8] = annotate_attributes(
            $field[8],
            join(',', sort keys %{ $gene_reason{$attribute{ID}} }),
            'pseudogene',
        );
    }
    elsif (($field[2] eq 'mRNA' || $field[2] eq 'transcript' ||
            $field[2] eq 'pseudogenic_transcript') &&
           defined $attribute{ID} && $transcript_reason{$attribute{ID}}) {
        $field[2] = 'pseudogenic_transcript';
        $field[8] = annotate_attributes(
            $field[8],
            join(',', @{ $transcript_reason{$attribute{ID}} }),
            'pseudogene',
        );
    }
    elsif (($field[2] eq 'exon' || $field[2] eq 'CDS') && defined $attribute{Parent}) {
        my @parent = split /,/, $attribute{Parent};
        my @retained_parent = grep { !$transcript_reason{$_} } @parent;
        next unless @retained_parent;
        if (@retained_parent != @parent) {
            $field[8] = set_attribute($field[8], 'Parent', join(',', @retained_parent));
        }
    }
    print {$gff_out} join("\t", @field), "\n";
}
close $gff_out;

my $pseudogenic_transcripts = scalar keys %transcript_reason;
my $pseudogenes = scalar keys %gene_reason;
print "Annotated $pseudogenes pseudogene(s) and "
    . "$pseudogenic_transcripts pseudogenic transcript(s) in $output\n";

sub read_fasta {
    my ($path) = @_;
    open my $in, '<', $path or die "Cannot read $path: $!\n";
    my (%sequence, $id);
    while (my $line = <$in>) {
        chomp $line;
        if ($line =~ /^>(\S+)/) {
            $id = $1;
            exists $sequence{$id} and die "Duplicate FASTA ID $id in $path\n";
            $sequence{$id} = '';
        }
        else {
            defined $id or die "Sequence before first FASTA header in $path\n";
            $line =~ s/\s+//g;
            $sequence{$id} .= uc $line;
        }
    }
    close $in;
    keys %sequence or die "No FASTA sequences found in $path\n";
    return %sequence;
}

sub parse_attributes {
    my ($text) = @_;
    my %attribute;
    for my $item (split /;/, $text) {
        my ($key, $value) = split /=/, $item, 2;
        $attribute{$key} = $value if defined $value;
    }
    return %attribute;
}

sub pseudogene_reason {
    my ($type, $attribute) = @_;
    my $is_pseudogene =
        $type eq 'pseudogene' ||
        $type eq 'pseudogenic_transcript' ||
        lc($attribute->{pseudo} // '') eq 'true' ||
        lc($attribute->{gene_biotype} // '') eq 'pseudogene' ||
        lc($attribute->{biotype} // '') eq 'pseudogene';
    return unless $is_pseudogene;
    return $attribute->{pseudogene_reason} // 'preexisting_pseudogene_annotation';
}

sub assemble_cds {
    my ($transcript_id, $segments, $reference) = @_;
    my ($seqid, $strand) = ($segments->[0]{seqid}, $segments->[0]{strand});
    exists $reference->{$seqid}
        or die "Reference sequence $seqid for $transcript_id is absent from $genome\n";
    ($strand eq '+' || $strand eq '-')
        or die "Invalid CDS strand $strand for $transcript_id\n";

    my $cds = '';
    for my $segment (sort { $a->{start} <=> $b->{start} } @$segments) {
        $segment->{seqid} eq $seqid && $segment->{strand} eq $strand
            or die "Inconsistent CDS sequence or strand for $transcript_id\n";
        $segment->{start} =~ /^\d+$/ && $segment->{end} =~ /^\d+$/ &&
            $segment->{start} >= 1 && $segment->{end} >= $segment->{start} &&
            $segment->{end} <= length($reference->{$seqid})
            or die "Invalid CDS coordinates for $transcript_id\n";
        $cds .= substr(
            $reference->{$seqid},
            $segment->{start} - 1,
            $segment->{end} - $segment->{start} + 1,
        );
    }
    if ($strand eq '-') {
        $cds = reverse $cds;
        $cds =~ tr/ACGTUMRWSYKVHDBN/TGCAAKYWSRMBDHVN/;
    }
    $cds =~ tr/U/T/;
    return $cds;
}

sub test_cds {
    my ($cds) = @_;
    my @reason;
    push @reason, 'unexpected_start_codon' unless $cds =~ /^ATG/;
    push @reason, 'unexpected_stop_codon' unless $cds =~ /(?:TAA|TAG|TGA)$/;

    my $length_remainder = length($cds) % 3;
    push @reason, 'incorrect_cds_length' if $length_remainder;
    if (!$length_remainder) {
        my $coding_end = length($cds) - 3;
        for (my $offset = 0; $offset < $coding_end; $offset += 3) {
            if (substr($cds, $offset, 3) =~ /^(?:TAA|TAG|TGA)$/) {
                push @reason, 'internal_stop_codon';
                last;
            }
        }
    }
    return @reason;
}

sub annotate_attributes {
    my ($attributes, $reason, $biotype) = @_;
    $attributes = set_attribute($attributes, 'gene_biotype', $biotype);
    $attributes = set_attribute($attributes, 'pseudo', 'true');
    return set_attribute($attributes, 'pseudogene_reason', $reason);
}

sub set_attribute {
    my ($attributes, $key, $value) = @_;
    my @item = split /;/, $attributes;
    my $updated = 0;
    for my $item (@item) {
        if ($item =~ /^\Q$key\E=/) {
            $item = "$key=$value";
            $updated = 1;
        }
    }
    push @item, "$key=$value" unless $updated;
    return join(';', @item);
}
