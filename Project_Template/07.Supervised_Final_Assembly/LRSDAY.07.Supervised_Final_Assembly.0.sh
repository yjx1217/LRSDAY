#!/usr/bin/env bash
set -euo pipefail

# Rescaffold and publish final outputs from the project's 07.Supervised_Final_Assembly.
# Usage: bash LRSDAY.07.Supervised_Final_Assembly.0.sh PREFIX [INPUT_FASTA]
prefix="${1:-}"
genome="$prefix.Final.fasta.raw.fa"
input_assembly="${2:-$genome}"
ref_genome_raw="${REF_GENOME_RAW:-../00.Reference_Genome/S288C.ASM205763v1.fa}"
ref_genome_noncore_masked="${REF_GENOME_MASKED:-../00.Reference_Genome/S288C.ASM205763v1.noncore_masked.fa}"
scaffolder="${SCAFFOLDER:-ragtag}"
gap_size="${GAP_SIZE:-5000}"
threads="${THREADS:-8}"

fail() { printf 'Error: %s\n' "$*" >&2; exit 1; }
if [[ ${1:-} == --help ]]; then
    printf '%s\n' 'Usage: bash LRSDAY.07.Supervised_Final_Assembly.0.sh PREFIX [INPUT_FASTA]' \
        'Default input: PREFIX.Final.fasta.raw.fa in the current directory.' \
        'Overrides: REF_GENOME_RAW, REF_GENOME_MASKED, SCAFFOLDER=ragtag|ragout, GAP_SIZE, THREADS.' \
        'Output: PREFIX.assembly.final.fa, .filter.pdf, .stats.txt, and .dotplots_summary_table.tsv.' \
        'Intermediates remain in a fresh PREFIX.rescaffold.* directory.'
    exit 0
fi
[[ $# -ge 1 && $# -le 2 ]] || fail 'Expected PREFIX and optionally INPUT_FASTA.'
#[[ $prefix =~ ^[A-Za-z0-9_]+(\.[A-Za-z0-9_]+)*$ ]] || fail 'Prefix must contain letters, numbers or underscores, optionally separated by dots.'
[[ $scaffolder == ragtag || $scaffolder == ragout ]] || fail 'SCAFFOLDER must be ragtag or ragout.'
[[ $threads =~ ^[1-9][0-9]*$ ]] || fail 'THREADS must be a positive integer.'
[[ $gap_size =~ ^[0-9]+$ ]] || fail 'GAP_SIZE must be a nonnegative integer.'
for input_file in "$input_assembly" "$ref_genome_raw" "$ref_genome_noncore_masked"; do
    [[ -s $input_file ]] || fail "Missing or empty input: $input_file"
done
absolute_file() {
    (cd "$(dirname "$1")" && printf '%s/%s\n' "$PWD" "$(basename "$1")")
}
input_assembly=$(absolute_file "$input_assembly")
ref_genome_raw=$(absolute_file "$ref_genome_raw")
ref_genome_noncore_masked=$(absolute_file "$ref_genome_noncore_masked")
module_dir=$PWD
# Legacy Conda activation scripts are not guaranteed to support nounset.
set +u
source ./../../env.sh
set -u
export PATH="$gnuplot_dir:$PATH"

# A fresh directory prevents reuse of RagTag/Ragout results from previous inputs.
# Retain reports and intermediates for review, including when a run fails.
work_dir=$(mktemp -d "$module_dir/$prefix.rescaffold.XXXXXX")
printf 'Rescaffolding work directory: %s\n' "$work_dir"
cd "$work_dir"
sed -e '/^[^>]/s/[^ATGCatgc]/N/g' "$ref_genome_noncore_masked" > ref_genome_noncore_masked.fa
if [[ $scaffolder == ragout ]]; then
    printf '%s\n' '.references = ref_genome' \
        ".target = $prefix" 'ref_genome.fasta = ./ref_genome_noncore_masked.fa' \
        "$prefix.fasta = $input_assembly" '.naming_ref = ref_genome' > "$prefix.ragout.recipe.txt"
    set +u
    source "$miniconda3_dir/activate" "$build_dir/ragout_conda_env"
    python3 "$ragout_dir/ragout" -o "${prefix}_ragout_out" --solid-scaffolds --overwrite \
        -t "$threads" "$prefix.ragout.recipe.txt"
    source "$miniconda3_dir/deactivate"
    set -u
    perl "$LRSDAY_HOME/scripts/adjust_assembly_by_ragoutAGP.pl" -i "$input_assembly" \
        -p "$prefix" -a "${prefix}_ragout_out/${prefix}_scaffolds.agp" -g "$gap_size"
    mv "$prefix.ragout.fa" "$prefix.assembly.rescaffolded.fa"
else
    set +u
    source "$miniconda3_dir/activate" "$build_dir/ragtag_conda_env"
    "$ragtag_dir/ragtag.py" scaffold -t "$threads" -f 500 -g "$gap_size" -r -u \
        -o "${prefix}_ragtag_out" ref_genome_noncore_masked.fa "$input_assembly"
    source "$miniconda3_dir/deactivate"
    set -u
    sed '/^>/s/_RagTag$//' "${prefix}_ragtag_out/ragtag.scaffold.fasta" > "$prefix.assembly.rescaffolded.fa"
fi
[[ -s $prefix.assembly.rescaffolded.fa ]] || fail 'Scaffolder produced an empty FASTA.'

# Keep chrI through chrXVI and chrMT, in that order, with sequences wrapped at 60 bases.
awk '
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
        for (r = 1; r <= 17; r++)
            for (i = 1; i <= n; i++)
                if (order[i] == r) {
                    print header[i]
                    for (j = 1; j <= length(sequence[i]); j += 60)
                        print substr(sequence[i], j, 60)
                }
    }
' "$prefix.assembly.rescaffolded.fa" > "$prefix.assembly.rescaffolded.ordered.fa"
mv "$prefix.assembly.rescaffolded.ordered.fa" "$prefix.assembly.rescaffolded.fa"
perl "$LRSDAY_HOME/scripts/cal_assembly_stats.pl" -i "$prefix.assembly.rescaffolded.fa" \
    -o "$prefix.assembly.rescaffolded.stats.txt"

# Retain module 04's genome-wide reference dotplot for manual review.
"$mummer4_dir/nucmer" -t "$threads" --maxmatch --nosimplify -p "$prefix.assembly.rescaffolded" \
    "$ref_genome_raw" "$prefix.assembly.rescaffolded.fa"
"$mummer4_dir/delta-filter" -m "$prefix.assembly.rescaffolded.delta" > "$prefix.assembly.rescaffolded.delta_filter"
# Explicit axes prevent overlapping chromosome coordinates in MUMmer versions
# that do not infer a multi-FASTA layout. "none" retains the legacy plot.
ref_centromeres="${REF_CENTROMERES_FASTA:-$LRSDAY_HOME/data/S288C.centromere.fa}"
plot_options=(--large --postscript)
if [[ "$ref_centromeres" != "none" ]]; then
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
command -v ps2pdf >/dev/null 2>&1 || fail 'ps2pdf is required to create the dotplot PDF.'
"$gnuplot_dir/gnuplot" < "$prefix.assembly.rescaffolded.filter_postscript.gp"
[[ -s $prefix.assembly.rescaffolded.filter.ps ]] || fail 'Gnuplot did not create the dotplot PostScript.'
ps2pdf "$prefix.assembly.rescaffolded.filter.ps" "$prefix.assembly.rescaffolded.filter.pdf"
python3 "$LRSDAY_HOME/scripts/summarize_dotplot_delta.py" \
    --delta "$prefix.assembly.rescaffolded.delta_filter" --sample "$prefix" \
    --calls "$prefix.assembly.rescaffolded.dotplots_summary_table.tsv"

# Publish only after scaffolding, statistics and plotting all succeed.
for output_file in "$prefix.assembly.rescaffolded.fa" \
    "$prefix.assembly.rescaffolded.filter.pdf" "$prefix.assembly.rescaffolded.stats.txt" \
    "$prefix.assembly.rescaffolded.dotplots_summary_table.tsv"; do
    [[ -s $output_file ]] || fail "Missing or empty output: $output_file"
done
mv -f "$prefix.assembly.rescaffolded.fa" "$module_dir/$prefix.assembly.final.fa"
mv -f "$prefix.assembly.rescaffolded.filter.pdf" "$module_dir/$prefix.assembly.final.filter.pdf"
mv -f "$prefix.assembly.rescaffolded.stats.txt" "$module_dir/$prefix.assembly.final.stats.txt"
mv -f "$prefix.assembly.rescaffolded.dotplots_summary_table.tsv" "$module_dir/$prefix.assembly.final.dotplots_summary_table.tsv"
# Remove evidence TSVs left by older successful runs of this prefix.
rm -f "$module_dir/$prefix.assembly.final.dotplot_summary.tsv" \
    "$module_dir/$prefix.assembly.final.dotplot_alignments.tsv"
printf '%s\n' "Outputs: $module_dir/$prefix.assembly.final.fa" \
    "         $module_dir/$prefix.assembly.final.filter.pdf" \
    "         $module_dir/$prefix.assembly.final.stats.txt" \
    "         $module_dir/$prefix.assembly.final.dotplots_summary_table.tsv" \
    "Intermediates: $work_dir"
