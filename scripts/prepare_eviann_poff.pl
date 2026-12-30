#!/usr/bin/env perl

use strict;
use warnings;
use Getopt::Long;

my ($gff, $proteins, $transcripts, $out_gff, $out_faa, $out_ffn);

GetOptions(
    'gff=s'         => \$gff,
    'proteins=s'    => \$proteins,
    'transcripts=s' => \$transcripts,
    'out-gff=s'     => \$out_gff,
    'out-faa=s'     => \$out_faa,
    'out-ffn=s'     => \$out_ffn,
) or die "Invalid arguments\n";

for my $required ($gff, $proteins, $transcripts, $out_gff, $out_faa, $out_ffn) {
    defined $required && length $required or die "All six file arguments are required\n";
}

open my $gff_in, '<', $gff or die "Cannot read $gff: $!\n";
my (%protein_gene, %gene_line, @gene_order);
while (my $line = <$gff_in>) {
    next if $line =~ /^#/ || $line =~ /^\s*$/;
    chomp $line;
    my @field = split /\t/, $line, 9;
    @field == 9 or die "Malformed GFF3 record in $gff\n";
    my %attribute = map {
        my ($key, $value) = split /=/, $_, 2;
        defined $value ? ($key => $value) : ();
    } split /;/, $field[8];

    if ($field[2] eq 'gene') {
        my $id = $attribute{ID} // die "Gene record lacks ID in $gff\n";
        my @poff_field = @field[0 .. 7];
        # Proteinortho's synteny parser only accepts CDS coordinate records.
        $poff_field[2] = 'CDS';
        $gene_line{$id} = join("\t", @poff_field, "ID=$id;Name=$id");
        push @gene_order, $id;
    }
    elsif (($field[2] eq 'mRNA' || $field[2] eq 'transcript') &&
           defined $attribute{ID} && defined $attribute{Parent}) {
        $protein_gene{$attribute{ID}} = $attribute{Parent}
            unless ($attribute{pseudo} // '') eq 'true';
    }
}
close $gff_in;

my $protein_genes = write_longest_by_gene($proteins, $out_faa, \%protein_gene, 'protein');
write_longest_by_gene($transcripts, $out_ffn, \%protein_gene, 'transcript');

open my $gff_out, '>', $out_gff or die "Cannot write $out_gff: $!\n";
for my $gene (@gene_order) {
    print {$gff_out} "$gene_line{$gene}\n" if $protein_genes->{$gene};
}
close $gff_out;

sub write_longest_by_gene {
    my ($input, $output, $id_to_gene, $label) = @_;
    open my $in, '<', $input or die "Cannot read $input: $!\n";

    my %best_sequence;
    my ($id, $sequence) = (undef, '');
    my $store = sub {
        return unless defined $id;
        my $gene = $id_to_gene->{$id};
        return unless defined $gene;
        if (!exists $best_sequence{$gene} || length($sequence) > length($best_sequence{$gene})) {
            $best_sequence{$gene} = $sequence;
        }
    };

    while (my $line = <$in>) {
        chomp $line;
        if ($line =~ /^>(\S+)/) {
            $store->();
            ($id, $sequence) = ($1, '');
        }
        else {
            defined $id or die "Sequence before first FASTA header in $input\n";
            $line =~ s/\s+//g;
            $sequence .= $line;
        }
    }
    $store->();
    close $in;

    keys %best_sequence or die "No mapped $label sequences found in $input\n";
    open my $out, '>', $output or die "Cannot write $output: $!\n";
    for my $gene (sort keys %best_sequence) {
        print {$out} ">$gene\n$best_sequence{$gene}\n";
    }
    close $out;
    return { map { $_ => 1 } keys %best_sequence };
}
