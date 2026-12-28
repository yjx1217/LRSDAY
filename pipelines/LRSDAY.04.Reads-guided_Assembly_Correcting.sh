#!/usr/bin/env bash
set -euo pipefail

# Run from the project's 04.Reference-guided_Assembly_Scaffolding directory.
# Usage: bash LRSDAY.04.Reads-guided_Assembly_Correcting.sh PREFIX FASTQ_PREFIX [THREADS] [OUTDIR] [RUN_CRAQ]
fail() { printf 'Error: %s\n' "$*" >&2; exit 1; }

if [[ ${1:-} == --help ]]; then
    printf '%s\n' \
        'Usage: bash LRSDAY.04.Reads-guided_Assembly_Correcting.sh PREFIX FASTQ_PREFIX [THREADS] [OUTDIR] [RUN_CRAQ]' \
        'Inputs: PREFIX.Final.fasta.raw.fa in the current directory and FASTQ_PREFIX.trimmed.fastq.gz in READS_DIR.' \
        'Reads and CRAQ installation are required only when RUN_CRAQ=true.' \
        'CRAQ uses the launcher and existing Perl selected by install_dependencies.sh (CRAQ_PERL_BIN).' \
        'READS_DIR defaults to ../00.Long_Reads/nanopore_basecalled_fast5_files.' \
        'Defaults: THREADS=8, OUTDIR=PREFIX, RUN_CRAQ=true. Use false to scaffold PREFIX.Final.fasta.raw.fa directly.' \
        'Rescaffolding work and PREFIX.assembly.final.* outputs are written in this Module 04 directory.' \
        'Overrides: READS_DIR, REF_GENOME_RAW, REF_GENOME_MASKED, SCAFFOLDER, GAP_SIZE, REF_CENTROMERES_FASTA.' \
        'CEN_CORRECT=true enables conservative S288C RagTag join correction and retains unplaced records (default false).' \
        'Reruns replace final outputs after success; OUTDIR is replaced only when RUN_CRAQ=true.'
    exit 0
fi

[[ $# -ge 2 && $# -le 5 ]] || fail 'Expected PREFIX FASTQ_PREFIX [THREADS] [OUTDIR] [RUN_CRAQ].'
prefix=$1
prefix2=$2
threads=${3:-8}
outdir=${4:-$prefix}
run_craq_enabled=${5:-true}
[[ $run_craq_enabled == true || $run_craq_enabled == false ]] || fail 'RUN_CRAQ must be true or false.'

[[ $prefix =~ ^[A-Za-z0-9_]+(\.[A-Za-z0-9_]+)*$ ]] || fail 'PREFIX must contain letters, numbers, or underscores, optionally separated by dots.'
[[ $prefix2 =~ ^[A-Za-z0-9][A-Za-z0-9_.-]*$ ]] || fail 'FASTQ_PREFIX contains invalid characters.'
[[ $threads =~ ^[1-9][0-9]*$ ]] || fail 'THREADS must be a positive integer.'
[[ -n $outdir ]] || fail 'OUTDIR must not be empty.'

assembly="${prefix}.Final.fasta.raw.fa"
reads_dir=${READS_DIR:-../00.Long_Reads/nanopore_basecalled_fast5_files}
reads="${reads_dir%/}/${prefix2}.trimmed.fastq.gz"
[[ -s $assembly && -r $assembly ]] || fail "Missing, empty, or unreadable assembly: $assembly"
if [[ $run_craq_enabled == true ]]; then
    [[ -s $reads && -r $reads ]] || fail "Missing, empty, or unreadable reads: $reads"
    reads_dir_abs=$(cd "$(dirname "$reads")" && pwd -P)
    reads_file_abs="$reads_dir_abs/$(basename "$reads")"
fi
module04_dir=$(pwd -P)
[[ -r ../../env.sh ]] || fail 'Integrated rescaffolding requires ../../env.sh.'
scaffolder=${SCAFFOLDER:-ragtag}
gap_size=${GAP_SIZE:-5000}
[[ $scaffolder == ragtag || $scaffolder == ragout ]] || fail 'SCAFFOLDER must be ragtag or ragout.'
[[ $gap_size =~ ^[0-9]+$ ]] || fail 'GAP_SIZE must be a nonnegative integer.'
absolute_from_module04() {
    (cd "$module04_dir" && cd "$(dirname "$1")" && printf '%s/%s\n' "$(pwd -P)" "$(basename "$1")")
}
ref_genome_raw=$(absolute_from_module04 "${REF_GENOME_RAW:-../00.Reference_Genome/S288C.ASM205763v1.fa}") || fail 'Raw reference path is invalid.'
ref_genome_noncore_masked=$(absolute_from_module04 "${REF_GENOME_MASKED:-../00.Reference_Genome/S288C.ASM205763v1.noncore_masked.fa}") || fail 'Masked reference path is invalid.'
[[ -s $ref_genome_raw ]] || fail "Missing or empty raw reference: $ref_genome_raw"
[[ -s $ref_genome_noncore_masked ]] || fail "Missing or empty masked reference: $ref_genome_noncore_masked"

out_name=$(basename "$outdir")
[[ $out_name != . && $out_name != .. && $out_name != / ]] || fail 'OUTDIR must name a directory, not its parent.'
out_parent=$(cd "$(dirname "$outdir")" && pwd -P) || fail "Output parent does not exist: $outdir"
outdir="$out_parent/$out_name"
[[ ! -L $outdir && ( ! -e $outdir || -d $outdir ) ]] || fail "Output path is not a regular directory: $outdir"
[[ $module04_dir/ != "$outdir/"* ]] || fail 'OUTDIR cannot contain the Module 04 directory.'
if [[ $run_craq_enabled == true ]]; then
    [[ $reads_file_abs != "$outdir/"* ]] || fail 'OUTDIR cannot contain the read input.'
fi

# Rescaffolding uses tool paths exported by the LRSDAY installer.
set +u
source ../../env.sh
set -u
cen_correct=${CEN_CORRECT:-false}
[[ $cen_correct == true || $cen_correct == false ]] || fail 'CEN_CORRECT must be true or false.'
if [[ $cen_correct == true ]]; then
    [[ $scaffolder == ragtag ]] || fail 'CEN_CORRECT requires RagTag.'
    [[ -x ${blast_dir:-}/blastn ]] || fail 'CEN_CORRECT requires blastn.'
    [[ -s $LRSDAY_HOME/data/S288C.centromere.fa && -s $LRSDAY_HOME/scripts/correct_centromere_scaffold_joins.py ]] || fail 'Missing S288C centromeres or correction script.'
fi
if [[ $run_craq_enabled == true ]]; then
    [[ -n ${craq_dir:-} && -x $craq_dir/craq ]] || fail 'CRAQ launcher is missing from the Conda environment.'
    [[ -f $craq_dir/../CRAQ/bin/craq && -f $craq_dir/../CRAQ/.source_commit ]] || \
        fail 'CRAQ archive installation is incomplete; rerun install_dependencies.sh.'
fi
command -v ps2pdf >/dev/null 2>&1 || fail 'ps2pdf is required to create the dotplot PDF.'

# A lock prevents two runs from replacing the same output concurrently.
lock_dir="${outdir}.lock"
mkdir "$lock_dir" 2>/dev/null || fail "Output is locked: $outdir"
backup_dir=
run_started=0
final_backup_dir=
rescaffolding_started=0
committed=0
final_required_outputs=(
    "$prefix.assembly.final.fa"
    "$prefix.assembly.final.filter.pdf"
    "$prefix.assembly.final.stats.txt"
    "$prefix.assembly.final.dotplots_summary_table.tsv"
)
final_outputs=(
    "${final_required_outputs[@]}"
    "$prefix.assembly.final.dotplot_summary.tsv"
    "$prefix.assembly.final.dotplot_alignments.tsv"
)

restore_final_outputs() {
    local name target backup_file
    [[ -n $final_backup_dir ]] || return 0
    for name in "${final_outputs[@]}"; do
        target="$module04_dir/$name"
        backup_file="$final_backup_dir/$name"
        if (( rescaffolding_started )) && [[ -e $target || -L $target ]]; then
            if [[ -f $target || -L $target ]]; then
                rm -f "$target" || { printf 'Error: Could not remove final output: %s\n' "$target" >&2; continue; }
            else
                printf 'Error: Final output is not a file: %s\n' "$target" >&2
                continue
            fi
        fi
        if [[ -f $backup_file ]]; then
            if [[ ! -e $target && ! -L $target ]]; then
                mv "$backup_file" "$target" || printf 'Error: Could not restore final output from %s\n' "$backup_file" >&2
            else
                printf 'Error: Could not restore final output; backup remains at %s\n' "$backup_file" >&2
            fi
        fi
    done
}

cleanup() {
    status=$?
    set +e
    if (( status != 0 && ! committed )); then
        restore_final_outputs
        if [[ -n $backup_dir && -d $backup_dir/old ]]; then
            if [[ -d $outdir && ! -L $outdir ]]; then
                rm -rf "$outdir" || printf 'Error: Could not remove failed CRAQ output at %s\n' "$outdir" >&2
            fi
            if [[ ! -e $outdir && ! -L $outdir ]]; then
                mv "$backup_dir/old" "$outdir" || printf 'Error: Could not restore old results from %s\n' "$backup_dir/old" >&2
            else
                printf 'Error: Could not restore old results; backup remains at %s\n' "$backup_dir/old" >&2
            fi
        elif (( run_started )) && [[ -d $outdir && ! -L $outdir ]]; then
            rm -rf "$outdir" || printf 'Error: Could not remove failed CRAQ output at %s\n' "$outdir" >&2
        fi
    fi
    if [[ -n $final_backup_dir && -d $final_backup_dir ]]; then
        rmdir "$final_backup_dir" 2>/dev/null || true
    fi
    if [[ -n $backup_dir && -d $backup_dir ]]; then
        rmdir "$backup_dir" 2>/dev/null || true
    fi
    rmdir "$lock_dir" 2>/dev/null || true
    return "$status"
}
trap cleanup EXIT
trap 'exit 129' HUP
trap 'exit 130' INT
trap 'exit 131' QUIT
trap 'exit 143' TERM

run_craq() {
    # CRAQ requires a fresh -D path. Keep the old directory until both stages succeed.
    [[ ! -L $outdir && ( ! -e $outdir || -d $outdir ) ]] || fail "Output path changed before rerun: $outdir"
    if [[ -d $outdir ]]; then
        backup_dir=$(mktemp -d "$out_parent/.${out_name}.backup.XXXXXX")
        mv "$outdir" "$backup_dir/old"
    fi
    [[ ! -e $outdir && ! -L $outdir ]] || fail "Output path changed before CRAQ: $outdir"
    run_started=1
    # CRAQ's -d and -D options need case-sensitive Perl option parsing.
    # The launcher selects the existing Perl; retain its LRSDAY module libraries.
    # Add CRAQ's conda tools for commands invoked by the Perl entry point.
    env PATH="$craq_dir:$PATH" \
        PERL5OPT="${PERL5OPT:+$PERL5OPT }-MGetopt::Long=:config,no_ignore_case" \
        "$craq_dir/craq" \
        -g "$assembly" \
        -sms "$reads" \
        -x map-ont \
        -q 20 -ln 5 -lf 0.85 \
        -b T -t "$threads" -pl F \
        -D "$outdir"
    [[ -d $outdir && ! -L $outdir && -s $outdir/runAQI_out/out_correct.fa ]] || fail "CRAQ did not produce a nonempty corrected FASTA: $outdir"
}

# Rescaffold the selected genome in Module 04 and generate the final FASTA,
# statistics, and reference dotplot here. The subshell contains Conda environment
# changes and the temporary work-directory change.
rescaffold_corrected_genome() (
    genome="$scaffold_input"
    cd "$module04_dir"
    export PATH="$gnuplot_dir:$PATH"
    work_dir=$(mktemp -d "$module04_dir/$prefix.rescaffold.XXXXXX")
    printf 'Rescaffolding work directory: %s\n' "$work_dir"
    cd "$work_dir"

    sed -e '/^[^>]/s/[^ATGCatgc]/N/g' "$ref_genome_noncore_masked" > ref_genome_noncore_masked.fa
    if [[ $scaffolder == ragout ]]; then
        printf '%s\n' '.references = ref_genome' \
            ".target = $prefix" 'ref_genome.fasta = ./ref_genome_noncore_masked.fa' \
            "$prefix.fasta = $genome" '.naming_ref = ref_genome' > "$prefix.ragout.recipe.txt"
        set +u
        source "$miniconda3_dir/activate" "$build_dir/ragout_conda_env"
        python3 "$ragout_dir/ragout" -o "${prefix}_ragout_out" --solid-scaffolds --overwrite \
            -t "$threads" "$prefix.ragout.recipe.txt"
        source "$miniconda3_dir/deactivate"
        set -u
        perl "$LRSDAY_HOME/scripts/adjust_assembly_by_ragoutAGP.pl" -i "$genome" \
            -p "$prefix" -a "${prefix}_ragout_out/${prefix}_scaffolds.agp" -g "$gap_size"
        mv "$prefix.ragout.fa" "$prefix.assembly.rescaffolded.fa"
    else
        set +u
        source "$miniconda3_dir/activate" "$build_dir/ragtag_conda_env"
        "$ragtag_dir/ragtag.py" scaffold -t "$threads" -f 500 -g "$gap_size" -r -u \
            -o "${prefix}_ragtag_out" ref_genome_noncore_masked.fa "$genome"
        source "$miniconda3_dir/deactivate"
        set -u
        if [[ $cen_correct == true ]]; then
            "$blast_dir/blastn" -task blastn-short -dust no -evalue 1e-9 \
                -query "$LRSDAY_HOME/data/S288C.centromere.fa" -subject "$genome" \
                -outfmt '6 qseqid sseqid qlen qstart qend pident sstart send' \
                -out "$prefix.cen_hits.tsv"
            python3 "$LRSDAY_HOME/scripts/correct_centromere_scaffold_joins.py" \
                --components "$genome" --hits "$prefix.cen_hits.tsv" \
                --scaffolds "${prefix}_ragtag_out/ragtag.scaffold.fasta" \
                --agp "${prefix}_ragtag_out/ragtag.scaffold.agp" \
                --audit "$prefix.cen_audit.tsv" --output "$prefix.assembly.rescaffolded.fa"
        else
            sed '/^>/s/_RagTag$//' "${prefix}_ragtag_out/ragtag.scaffold.fasta" > "$prefix.assembly.rescaffolded.fa"
        fi
    fi
    [[ -s $prefix.assembly.rescaffolded.fa ]] || fail 'Scaffolder produced an empty FASTA.'

    # Order chrI through chrXVI and chrMT, wrapping sequence lines at 60 bases.
    awk -v keep_unplaced="$cen_correct" '
        BEGIN {
            split("I II III IV V VI VII VIII IX X XI XII XIII XIV XV XVI", roman, " ")
            for (i = 1; i <= 16; i++) rank["chr" roman[i]] = i
            rank["chrMT"] = 17
        }
        /^>/ {
            n++
            header[n] = $0
            name = substr($0, 2)
            sub(/[[:space:]].*$/, "", name)
            order[n] = (name in rank) ? rank[name] : 18
            next
        }
        { sequence[n] = sequence[n] $0 }
        END {
            for (r = 1; r <= (keep_unplaced == "true" ? 18 : 17); r++)
                for (i = 1; i <= n; i++)
                    if (order[i] == r) {
                        print header[i]
                        for (j = 1; j <= length(sequence[i]); j += 60)
                            print substr(sequence[i], j, 60)
                    }
        }
    ' "$prefix.assembly.rescaffolded.fa" > "$prefix.assembly.rescaffolded.ordered.fa"
    mv "$prefix.assembly.rescaffolded.ordered.fa" "$prefix.assembly.rescaffolded.fa"
    [[ -s $prefix.assembly.rescaffolded.fa ]] || fail 'No recognized chromosome remained after ordering.'
    perl "$LRSDAY_HOME/scripts/cal_assembly_stats.pl" -i "$prefix.assembly.rescaffolded.fa" \
        -o "$prefix.assembly.rescaffolded.stats.txt"

    "$mummer4_dir/nucmer" -t "$threads" --maxmatch --nosimplify -p "$prefix.assembly.rescaffolded" \
        "$ref_genome_raw" "$prefix.assembly.rescaffolded.fa"
    "$mummer4_dir/delta-filter" -m "$prefix.assembly.rescaffolded.delta" > "$prefix.assembly.rescaffolded.delta_filter"
    ref_centromeres="${REF_CENTROMERES_FASTA:-$LRSDAY_HOME/data/S288C.centromere.fa}"
    plot_options=(--large --postscript)
    if [[ $ref_centromeres != none ]]; then
        plot_options+=(-R "$ref_genome_raw" -Q "$prefix.assembly.rescaffolded.fa")
    fi
    "$mummer4_dir/mummerplot" "${plot_options[@]}" "$prefix.assembly.rescaffolded.delta_filter" \
        -p "$prefix.assembly.rescaffolded.filter"
    perl "$LRSDAY_HOME/scripts/fine_tune_gnuplot.pl" -i "$prefix.assembly.rescaffolded.filter.gp" \
        -o "$prefix.assembly.rescaffolded.filter_adjust.gp" -r "$ref_genome_raw" -q "$prefix.assembly.rescaffolded.fa" \
        --centromeres "$ref_centromeres" \
        --centromere-table "$prefix.assembly.rescaffolded.reference_centromeres.tsv"
    awk -v ps_file="$prefix.assembly.rescaffolded.filter.ps" '
        /^[[:space:]]*set[[:space:]]+output[[:space:]]/ {
            print "set output \"" ps_file "\""
            found = 1
            next
        }
        { print }
        END { if (!found) exit 1 }
    ' "$prefix.assembly.rescaffolded.filter_adjust.gp" > "$prefix.assembly.rescaffolded.filter_postscript.gp" \
        || fail 'Plot script has no output command.'
    "$gnuplot_dir/gnuplot" < "$prefix.assembly.rescaffolded.filter_postscript.gp"
    [[ -s $prefix.assembly.rescaffolded.filter.ps ]] || fail 'Gnuplot did not create the dotplot PostScript.'
    ps2pdf "$prefix.assembly.rescaffolded.filter.ps" "$prefix.assembly.rescaffolded.filter.pdf"
    python3 "$LRSDAY_HOME/scripts/summarize_dotplot_delta.py" \
        --delta "$prefix.assembly.rescaffolded.delta_filter" --sample "$prefix" \
        --calls "$prefix.assembly.rescaffolded.dotplots_summary_table.tsv"

    for output_file in "$prefix.assembly.rescaffolded.fa" \
        "$prefix.assembly.rescaffolded.filter.pdf" "$prefix.assembly.rescaffolded.stats.txt" \
        "$prefix.assembly.rescaffolded.dotplots_summary_table.tsv"; do
        [[ -s $output_file ]] || fail "Missing or empty rescaffolding output: $output_file"
    done
    mv -f "$prefix.assembly.rescaffolded.fa" "$module04_dir/$prefix.assembly.final.fa"
    mv -f "$prefix.assembly.rescaffolded.filter.pdf" "$module04_dir/$prefix.assembly.final.filter.pdf"
    mv -f "$prefix.assembly.rescaffolded.stats.txt" "$module04_dir/$prefix.assembly.final.stats.txt"
    mv -f "$prefix.assembly.rescaffolded.dotplots_summary_table.tsv" "$module04_dir/$prefix.assembly.final.dotplots_summary_table.tsv"
    rm -f "$module04_dir/$prefix.assembly.final.dotplot_summary.tsv" \
        "$module04_dir/$prefix.assembly.final.dotplot_alignments.tsv"
    printf '%s\n' "Outputs: $module04_dir/$prefix.assembly.final.fa" \
        "         $module04_dir/$prefix.assembly.final.filter.pdf" \
        "         $module04_dir/$prefix.assembly.final.stats.txt" \
        "         $module04_dir/$prefix.assembly.final.dotplots_summary_table.tsv" \
        "Intermediates: $work_dir"
)

run_rescaffolding() {
    local name target
    # Rescaffolding publishes four final files. Move old outputs aside so its new
    # outputs cannot be confused with files left by a previous run.
    final_backup_dir=$(mktemp -d "$module04_dir/.${prefix}.craq_rescaffold.backup.XXXXXX")
    for name in "${final_outputs[@]}"; do
        target="$module04_dir/$name"
        [[ ! -e $target || ( -f $target && ! -L $target ) ]] || fail "Final output is not a regular file: $target"
        if [[ -f $target ]]; then
            mv "$target" "$final_backup_dir/$name"
        fi
    done
    rescaffolding_started=1
    rescaffold_corrected_genome
    for name in "${final_required_outputs[@]}"; do
        [[ -s $module04_dir/$name ]] || fail "Rescaffolding did not produce a nonempty output: $module04_dir/$name"
    done
}

scaffold_input="$module04_dir/$assembly"
if [[ $run_craq_enabled == true ]]; then
    run_craq
    scaffold_input="$outdir/runAQI_out/out_correct.fa"
else
    printf 'Skipping CRAQ; scaffolding raw assembly: %s\n' "$scaffold_input"
fi
run_rescaffolding
committed=1
if [[ -n $final_backup_dir ]]; then
    rm -rf "$final_backup_dir" || printf 'Warning: Could not remove previous final outputs at %s\n' "$final_backup_dir" >&2
    final_backup_dir=
fi
if [[ -n $backup_dir ]]; then
    rm -rf "$backup_dir" || printf 'Warning: Could not remove old results at %s\n' "$backup_dir" >&2
    backup_dir=
fi

printf 'LRSDAY message: Rescaffolding completed successfully. RUN_CRAQ=%s; input: %s; final assembly: %s\n' \
    "$run_craq_enabled" "$scaffold_input" "$module04_dir/$prefix.assembly.final.fa"
