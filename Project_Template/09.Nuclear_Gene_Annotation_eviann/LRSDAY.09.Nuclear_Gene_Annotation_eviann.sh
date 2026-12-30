#!/usr/bin/env bash

set -euo pipefail

#######################################
# load environment variables for LRSDAY
# Legacy generated env.sh may expand an unset PERL5LIB.
set +u
source ./../../env.sh
set -u

#######################################
# set project-specific variables
prefix="CPG_1a" # Sample prefix: letters, numbers, and underscores only.
genome_assembly="./../07.Supervised_Final_Assembly/$prefix.assembly.final.fa" # Final assembly FASTA.
chrMT_tag="chrMT" # Mitochondrial sequence names separated by ';'.
transcript_evidence="$LRSDAY_HOME/data/SGDref.PoFF.ffn" # Combined related-species transcript FASTA.
protein_evidence="$LRSDAY_HOME/data/Proteome_DB_for_annotation.CDhit_I95.fa" # Combined related-species protein FASTA.
threads=8 # Number of EviAnn and tRNAscan-SE threads.
eviann_runner="$LRSDAY_HOME/scripts/run_eviann_case2.sh" # LRSDAY EviAnn Case 2 runner.
eviann_bin="$eviann_dir/eviann.sh" # EviAnn installed by install_dependencies.sh.
trnascan_bin="$trnascan_dir/tRNAscan-SE" # tRNAscan-SE installed by install_dependencies.sh.
debug="no" # Use "yes" to retain the runner output directory.

#######################################
# process the pipeline

die() {
    echo "LRSDAY error: $*" >&2
    exit 1
}

validate_file() {
    local label=$1 file=$2
    [[ -s $file ]] || die "$label is missing or empty: $file"
}

validate_fasta() {
    local label=$1 file=$2
    validate_file "$label" "$file"
    awk '
        /^>/ {
            if (header && !sequence) bad = 1
            id = substr($1, 2)
            if (!length(id) || seen[id]++) bad = 1
            header = 1
            sequence = 0
            next
        }
        NF {
            if (!header) bad = 1
            sequence = 1
        }
        END { exit(bad || !header || !sequence) }
    ' "$file" || die "$label has invalid FASTA records or duplicate IDs: $file"
}

[[ $prefix =~ ^[[:alnum:]_]+$ ]] || die "invalid prefix: $prefix"
[[ $threads =~ ^[1-9][0-9]*$ ]] || die "threads must be a positive integer: $threads"
[[ $debug == yes || $debug == no ]] || die "debug must be 'yes' or 'no': $debug"
validate_file "genome assembly" "$genome_assembly"
[[ -x $eviann_runner ]] || die "EviAnn runner is not executable: $eviann_runner"

# Scope the Perl environment to EviAnn instead of the legacy CPAN/MAKER tree.
source "$LRSDAY_HOME/scripts/eviann_perl_env.sh"
configure_eviann_perl "$trnascan_bin" || die "cannot configure EviAnn Perl"

# Hold the lock while selecting previous evidence and replacing this prefix's outputs.
module09_lock="$(pwd -P)/.${prefix}.LRSDAY.09.lock"
mkdir -- "$module09_lock" ||
    die "another same-prefix module 09 run may be active, or a stale lock exists: $module09_lock"
trap 'rmdir -- "$module09_lock"' EXIT
trap 'exit 129' HUP
trap 'exit 130' INT
trap 'exit 131' QUIT
trap 'exit 143' TERM

genome_tag=$prefix
chrmt_list="$genome_tag.assembly.chrMT.list"
nuclear_genome="$genome_tag.assembly.nuclear_genome.fa"
tidy_genome="$genome_tag.assembly.nuclear_genome.tidy.fa"
runner_output="$genome_tag.eviann_case2_output"

previous_transcripts="$genome_tag.nuclear_genome.PoFF.ffn"
previous_proteins="$genome_tag.nuclear_genome.pep.fa"
if [[ -e $previous_transcripts || -L $previous_transcripts ||
      -e $previous_proteins || -L $previous_proteins ]]; then
    validate_fasta "previous transcript evidence" "$previous_transcripts"
    validate_fasta "previous protein evidence" "$previous_proteins"
    protein_database="$LRSDAY_HOME/data/Proteome_DB_for_annotation.CDhit_I95.fa"
    validate_fasta "bundled protein database" "$protein_database"
    cdhit_bin=${CDHIT_BIN:-cd-hit}
    cdhit_bin=$(command -v -- "$cdhit_bin") ||
        die "CD-HIT is unavailable; install cd-hit on PATH or set CDHIT_BIN"
    [[ -x $cdhit_bin ]] || die "CD-HIT is not executable: $cdhit_bin"
    cdhit_memory_mb=${CDHIT_MEMORY_MB:-16000}
    [[ $cdhit_memory_mb =~ ^[0-9]+$ ]] || die "CDHIT_MEMORY_MB must be a nonnegative integer"

    # Keep each run's evidence outside the runner's cleanup directory, even on failure.
    evidence_dir=$(mktemp -d "$(pwd -P)/$genome_tag.eviann_evidence.XXXXXX")
    echo "Preparing annotation evidence from previous outputs in: $evidence_dir"
    cp -- "$previous_transcripts" "$previous_proteins" "$evidence_dir/"
    transcript_evidence="$evidence_dir/$previous_transcripts"
    protein_evidence="$evidence_dir/proteins.CDhit_I95.fa"
    awk -v tag="${prefix}_previous_" '/^>/ { sub(/^>/, ">" tag) } { print }' \
        "$evidence_dir/$previous_proteins" > "$evidence_dir/proteins.combined.fa"
    awk '/^>/ { sub(/^>/, ">DB_") } { print }' \
        "$protein_database" >> "$evidence_dir/proteins.combined.fa"

    "$cdhit_bin" \
        -i "$evidence_dir/proteins.combined.fa" \
        -o "$protein_evidence" \
        -c 0.95 -n 5 -aS 0.90 -aL 0.90 \
        -d 0 -T "$threads" -M "$cdhit_memory_mb" \
        > "$evidence_dir/cd-hit.log" 2>&1 ||
        die "CD-HIT failed; evidence and log retained in: $evidence_dir"
    validate_fasta "clustered protein evidence" "$protein_evidence"
    validate_file "CD-HIT cluster assignments" "$protein_evidence.clstr"
else
    echo "No previous annotation evidence found; using configured evidence."
fi
validate_file "transcript evidence" "$transcript_evidence"
validate_file "protein evidence" "$protein_evidence"
echo "Transcript evidence: $transcript_evidence"
echo "Protein evidence: $protein_evidence"

printf '%s\n' "$chrMT_tag" | tr ';' '\n' > "$chrmt_list"
"$perl_bin" "$LRSDAY_HOME/scripts/select_fasta_by_list.pl" \
    -i "$genome_assembly" \
    -l "$chrmt_list" \
    -m reverse \
    -o "$nuclear_genome"
"$perl_bin" "$LRSDAY_HOME/scripts/tidy_fasta.pl" \
    -i "$nuclear_genome" \
    -o "$tidy_genome"

EVIANN_BIN="$eviann_bin" \
TRNASCAN_BIN="$trnascan_bin" \
PATH="$eviann_dir:$trnascan_dir:$minimap2_dir:$hisat2_dir:$PATH" \
    "$eviann_runner" \
    "$tidy_genome" \
    "$transcript_evidence" \
    "$protein_evidence" \
    "$runner_output" \
    "$threads"

eviann_prefix=$(basename -- "$tidy_genome")
eviann_gff="$runner_output/$eviann_prefix.pseudo_label.gff"
eviann_proteins="$runner_output/$eviann_prefix.proteins.fasta"
eviann_transcripts="$runner_output/$eviann_prefix.transcripts.fasta"

validate_file "EviAnn GFF3" "$eviann_gff"
validate_file "EviAnn protein FASTA" "$eviann_proteins"
validate_file "EviAnn transcript FASTA" "$eviann_transcripts"

"$perl_bin" "$LRSDAY_HOME/scripts/annotate_pseudogenes_in_gff3.pl" \
    --genome "$tidy_genome" \
    --gff "$eviann_gff" \
    --output "$genome_tag.nuclear_genome.gff3" \
    --report "$genome_tag.nuclear_genome.manual_check.list"
cp -- "$eviann_proteins" "$genome_tag.nuclear_genome.pep.fa"
cp -- "$eviann_transcripts" "$genome_tag.nuclear_genome.transcripts.fa"

"$perl_bin" "$LRSDAY_HOME/scripts/prepare_eviann_poff.pl" \
    --gff "$genome_tag.nuclear_genome.gff3" \
    --proteins "$genome_tag.nuclear_genome.pep.fa" \
    --transcripts "$genome_tag.nuclear_genome.transcripts.fa" \
    --out-gff "$genome_tag.nuclear_genome.PoFF.gff" \
    --out-faa "$genome_tag.nuclear_genome.PoFF.faa" \
    --out-ffn "$genome_tag.nuclear_genome.PoFF.ffn"

if [[ $debug == no ]]; then
    rm -f -- "$chrmt_list" "$nuclear_genome"
    rm -rf -- "$runner_output"
fi

echo
echo "LRSDAY message: EviAnn nuclear gene annotation completed successfully! :)"
echo
