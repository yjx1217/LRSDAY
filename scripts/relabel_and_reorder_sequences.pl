#!/usr/bin/perl
use warnings;
use strict;
use Getopt::Long;

##############################################################
#  script: relabel_and_reorder_sequences.pl
#  author: Jia-Xing Yue (GitHub ID: yjx1217)
#  last edited: 2017.06.17
#  description: relabel and reorder sequences
#  example: perl relabel_and_reorder_sequences.pl -i input.fa -o output.fa -m modification_instruction_list
##############################################################


my ($input, $output, $modification);

GetOptions('i|input:s' => \$input, # input sequences in fasta format 
	   'o|output:s' => \$output, # output sequences in fasta format
           'm|modification:s' => \$modification); # manually edited modification instruction list (each row goes like: old_id,orientation,new_id(if renaming is needed))


my $input_fh = read_file($input);
my %input = parse_fasta_file($input_fh);

my $modification_fh = read_file($modification);

my @instructions;
my %output_names;
while (<$modification_fh>) {
    chomp;
    s/\r$//;
    /^#/ and next;
    /^\s*$/ and next;
    my ($old_name, $orientation, $new_name);
    if ($_ =~ /,/) {
        my @fields = split /,/, $_, -1;
        die "Invalid modification row $. in $modification: expected old_id,+/-,new_id\n"
            unless @fields == 3 && $fields[1] =~ /^[+-]$/;
        ($old_name, $orientation, $new_name) = @fields;
        $new_name = $old_name if $new_name eq '';
    } else {
        ($old_name, $orientation, $new_name) = ($_, '+', $_);
    }
    die "Modification row $. in $modification: source ID '$old_name' is absent from $input. " .
        "Column 1 must match the input FASTA ID exactly; use the list reviewed for this assembly.\n"
        unless exists $input{$old_name};
    die "Modification row $. in $modification: source ID '$old_name' has an empty sequence in $input\n"
        unless length $input{$old_name};
    die "Invalid output ID '$new_name' at row $. in $modification\n"
        unless $new_name =~ /^\S+$/;
    die "Duplicate output ID '$new_name' at row $. in $modification\n" if $output_names{$new_name}++;
    push @instructions, [$old_name, $orientation, $new_name];
}
die "No sequence instructions in $modification\n" unless @instructions;

# Validate the complete list before creating/truncating any output.
my $output_fh = write_file($output);
for my $instruction (@instructions) {
    my ($old_name, $orientation, $new_name) = @$instruction;
    my $seq = $input{$old_name};
    $seq = revcom($seq) if $orientation eq '-';
    print $output_fh ">$new_name\n$seq\n";
}


sub read_file {
    my $file = shift @_;
    my $fh;
    if ($file =~ /\.gz$/) {
        open($fh, "gunzip -c $file |") or die "can't open pipe to $file";
    } else {
        open($fh, $file) or die "can't open $file";
    }
    return $fh;
}

sub write_file {
    my $file = shift @_;
    my $fh;
    if ($file =~ /.gz$/) {
        open($fh, "| gzip -c >$file") or die "can't open $file\n";
    } else {
        open($fh, ">$file") or die "can't open $file\n";
    }
    return $fh;
}  

sub parse_fasta_file {
    my $fh = shift @_;
    my %seq;
    my $seq_name = "";
    my $flag = 0;
    while (<$fh>) {
        chomp;
        s/\r$//;
        if(/^\s*$/) {
            next;
        } elsif (/^\s*\#/) {
            next;
        } elsif (/^>(\S+)/) {
            $seq_name = $1;
            die "Duplicate FASTA ID '$seq_name' in $input\n" if exists $seq{$seq_name};
            $seq{$seq_name} = "";
        } else {
            die "Sequence before a FASTA header in $input\n" unless length $seq_name;
            $seq{$seq_name} .= $_;
        }
    }
    return %seq;
}

sub revcom {
    my $seq = shift @_;
    my $seq_revcom = reverse $seq;
    $seq_revcom =~ tr/ATGCNatgcn/TACGNtacgn/;
    return $seq_revcom;
}
