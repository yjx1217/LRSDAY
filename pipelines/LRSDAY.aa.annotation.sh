#!/usr/bin/env bash
set -euo pipefail

# Integrated modules 08–15; shared LRSDAY parsers/tools remain dependencies.
usage() {
    cat <<'EOF'
Usage: bash LRSDAY.aa.annotation.sh PREFIX GENOME_ASSEMBLY [CHRMT_TAG [THREADS [EVIANN_ROUNDS]]]

Run centromere, EviAnn + tRNA, mitochondrial, TE, X, Y-prime, orthology,
and whole-assembly annotation integration in this module's output directory.
Keep the module-15 tidy genome/GFF3/CDS/protein files, translation reports,
and chrMT list, plus PREFIX.annotation.gff3 and PREFIX.annotation.log. Remove
intermediates after success; retain failed work and previous final outputs.
Round 1 uses configured evidence; later rounds use the preceding round's PoFF
transcripts and full proteins merged with the bundled database via CD-HIT.
Only the last round is integrated.
For CRAQ-corrected inputs, run Module 04 and review PREFIX.assembly.final.fa
before passing that final assembly here. CRAQ runs in Module 04.

Defaults: CHRMT_TAG=chrMT (semicolon-separated names), THREADS=8, EVIANN_ROUNDS=1.
EVIANN_ROUNDS accepts 1, 2, or 3; the fifth argument overrides the environment.
Environment overrides (use absolute paths):
  LRSDAY_HOME             installation root (default: two levels above script)
  OUTPUT_DIR              output directory (default: script directory)
  LOG_DIR                 run log directory (default: OUTPUT_DIR)
  INCLUDE_MITO=yes|no      annotate mitochondria when present (default: yes)
  MITO_GENETIC_CODE=3      mitochondrial translation table
  PROTEINORTHO_SEARCH=diamond|blastp
  CENTROMERE_QUERY, TRANSCRIPT_EVIDENCE, PROTEIN_EVIDENCE
  CDHIT_BIN=cd-hit, CDHIT_MEMORY_MB=16000 (needed only for later rounds)
  TE_LIBRARY, LTR_LIBRARY, X_HMM_QUERY, Y_QUERY, REF_POFF_FAA, REF_POFF_GFF
  X_COMPLETENESS_CUTOFF=300, Y_COMPLETENESS_CUTOFF=3500

Requires the installed x86-64 Linux LRSDAY environment and Python 3.
Example, from a copied project's aa.annotation directory:
  bash LRSDAY.aa.annotation.sh SAMPLE /absolute/path/project/04.Reference-guided_Assembly_Scaffolding/SAMPLE.assembly.final.fa chrMT 8
EOF
}

die() {
    echo "LRSDAY error: $*" >&2
    exit 1
}

validate_file() {
    [[ -s $2 && -r $2 ]] || die "$1 is missing, empty, or unreadable: $2"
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

absolute_path() {
    printf '%s/%s\n' "$(cd -- "$(dirname -- "$1")" && pwd -P)" "$(basename -- "$1")"
}

# Run stage bodies in subshells so their cwd, local variables, and traps cannot
# affect another stage or the outer lock/publication transaction.
prepare_nuclear_genome() {
    printf '%s\n' "$chrMT_tag" | tr ';' '\n' > "$prefix.assembly.chrMT.list"
    "$perl_bin" "$LRSDAY_HOME/scripts/select_fasta_by_list.pl" -i "$genome_assembly" \
        -l "$prefix.assembly.chrMT.list" -m reverse -o "$prefix.assembly.nuclear_genome.fa"
    "$perl_bin" "$LRSDAY_HOME/scripts/tidy_fasta.pl" -i "$prefix.assembly.nuclear_genome.fa" \
        -o "$prefix.assembly.nuclear_genome.tidy.fa"
}

annotate_centromeres() (
    prepare_nuclear_genome
    "$exonerate_dir/exonerate" --showvulgar no --showcigar no --showalignment no \
        --showtargetgff yes --bestn 1 "$centromere_query" "$prefix.assembly.nuclear_genome.tidy.fa" \
        > "$prefix.centromere.exonerate.gff"
    "$perl_bin" "$LRSDAY_HOME/scripts/exonerate_gff2gff3.pl" -i "$prefix.centromere.exonerate.gff" \
        -o "$prefix.centromere.gff3.tmp" -t "$prefix"
    "$perl_bin" "$LRSDAY_HOME/scripts/tidy_maker_gff3.pl" -r "$prefix.assembly.nuclear_genome.tidy.fa" \
        -i "$prefix.centromere.gff3.tmp" -o "$prefix.nuclear_genome.centromere.gff3" -t "$prefix"
)

annotate_nuclear_genes() (
    prepare_nuclear_genome
    local round round_output evidence_dir cdhit_bin cdhit_memory_mb
    local protein_database="$LRSDAY_HOME/data/Proteome_DB_for_annotation.CDhit_I95.fa"
    local round_transcripts="$transcript_evidence" round_proteins="$protein_evidence"
    for (( round = 1; round <= eviann_rounds; round++ )); do
        # Separate directories keep previous evidence outside runner cleanup.
        round_output="$prefix.eviann_case2_output.round$round"
        printf '\nEviAnn round %s/%s\nTranscript evidence: %s\nProtein evidence: %s\n' \
            "$round" "$eviann_rounds" "$round_transcripts" "$round_proteins"
        EVIANN_BIN="$eviann_dir/eviann.sh" TRNASCAN_BIN="$trnascan_dir/tRNAscan-SE" \
        PATH="$eviann_dir:$trnascan_dir:$minimap2_dir:$hisat2_dir:$PATH" \
            "$LRSDAY_HOME/scripts/run_eviann_case2.sh" "$prefix.assembly.nuclear_genome.tidy.fa" \
            "$round_transcripts" "$round_proteins" "$round_output" "$threads"
        eviann_output="$round_output/$prefix.assembly.nuclear_genome.tidy.fa"
        validate_file "EviAnn round $round GFF3" "$eviann_output.pseudo_label.gff"
        validate_file "EviAnn round $round proteins" "$eviann_output.proteins.fasta"
        validate_file "EviAnn round $round transcripts" "$eviann_output.transcripts.fasta"
        "$perl_bin" "$LRSDAY_HOME/scripts/annotate_pseudogenes_in_gff3.pl" \
            --genome "$prefix.assembly.nuclear_genome.tidy.fa" --gff "$eviann_output.pseudo_label.gff" \
            --output "$prefix.nuclear_genome.gff3" --report "$prefix.nuclear_genome.manual_check.list"
        cp -- "$eviann_output.proteins.fasta" "$prefix.nuclear_genome.pep.fa"
        cp -- "$eviann_output.transcripts.fasta" "$prefix.nuclear_genome.transcripts.fa"
        if awk -F '\t' '$3 == "gene" {found = 1} END {exit !found}' "$prefix.nuclear_genome.gff3"; then
            "$perl_bin" "$LRSDAY_HOME/scripts/prepare_eviann_poff.pl" --gff "$prefix.nuclear_genome.gff3" \
                --proteins "$prefix.nuclear_genome.pep.fa" --transcripts "$prefix.nuclear_genome.transcripts.fa" \
                --out-gff "$prefix.nuclear_genome.PoFF.gff" --out-faa "$prefix.nuclear_genome.PoFF.faa" \
                --out-ffn "$prefix.nuclear_genome.PoFF.ffn"
        else
            : > "$prefix.nuclear_genome.PoFF.gff"
            : > "$prefix.nuclear_genome.PoFF.faa"
            : > "$prefix.nuclear_genome.PoFF.ffn"
        fi
        if (( round < eviann_rounds )); then
            # Match Module 09 reuse; snapshot before the next round replaces outputs.
            validate_fasta "previous transcript evidence" "$prefix.nuclear_genome.PoFF.ffn"
            validate_fasta "previous protein evidence" "$prefix.nuclear_genome.pep.fa"
            validate_fasta "bundled protein database" "$protein_database"
            cdhit_bin=$(command -v -- "${CDHIT_BIN:-cd-hit}") ||
                die "CD-HIT is unavailable; install cd-hit on PATH or set CDHIT_BIN"
            [[ -x $cdhit_bin ]] || die "CD-HIT is not executable: $cdhit_bin"
            cdhit_memory_mb=${CDHIT_MEMORY_MB:-16000}
            [[ $cdhit_memory_mb =~ ^[0-9]+$ ]] || die "CDHIT_MEMORY_MB must be a nonnegative integer"
            evidence_dir="$(pwd -P)/$prefix.eviann_evidence.round$((round + 1))"
            mkdir -- "$evidence_dir"
            cp -- "$prefix.nuclear_genome.PoFF.ffn" "$prefix.nuclear_genome.pep.fa" "$evidence_dir/"
            round_transcripts="$evidence_dir/$prefix.nuclear_genome.PoFF.ffn"
            round_proteins="$evidence_dir/proteins.CDhit_I95.fa"
            awk -v tag="${prefix}_previous_" '/^>/ { sub(/^>/, ">" tag) } { print }' \
                "$evidence_dir/$prefix.nuclear_genome.pep.fa" > "$evidence_dir/proteins.combined.fa"
            awk '/^>/ { sub(/^>/, ">DB_") } { print }' \
                "$protein_database" >> "$evidence_dir/proteins.combined.fa"
            echo "Preparing next-round annotation evidence in: $evidence_dir"
            "$cdhit_bin" -i "$evidence_dir/proteins.combined.fa" -o "$round_proteins" \
                -c 0.95 -n 5 -aS 0.90 -aL 0.90 -d 0 -T "$threads" -M "$cdhit_memory_mb" \
                > "$evidence_dir/cd-hit.log" 2>&1 ||
                die "CD-HIT failed; evidence and log retained in: $evidence_dir"
            validate_fasta "clustered protein evidence" "$round_proteins"
            validate_file "CD-HIT cluster assignments" "$round_proteins.clstr"
        fi
    done
)

annotate_mitochondrial_genes() (
    # Keep MFAnnot's scratch under the module-owned work directory as well.
    export PERL5LIB="${PERL5LIB:-}:$pirobject_dir/lib"
    export RNAFINDER_CFG_PATH="$rnafinder_dir" MF2SQN_LIB="$mf2sqn_dir/lib"
    export MFANNOT_LIB_PATH="$mfannot_data_dir/protein_collections"
    export MFANNOT_EXT_CFG_PATH="$mfannot_data_dir/config" MFANNOT_MOD_PATH="$mfannot_data_dir/models"
    export BLASTMAT="$blast_matrices_dir" EGC="$mfannot_data_dir/EGC"
    export ERPIN_MOD_PATH="$mfannot_data_dir/models/Erpin_models" PIR_DATAMODEL_PATH="$pirobject_dir/PirModels"
    export PATH="$flip_dir:$blast_dir:$muscle_dir:$umac_dir:$hmmer_dir:$erpin_dir:$tbl2asn_dir:$pirobject_dir:$pirmodels_dir:$hmmsearchwc_dir:$exonerate_dir:$emboss_dir:$mf2sqn_dir:$grab_fasta_dir:$rnafinder_dir:$mfannot_dir:$PATH"
    printf '%s\n' "$chrMT_tag" | tr ';' '\n' > "$prefix.assembly.chrMT.list"
    "$perl_bin" "$LRSDAY_HOME/scripts/select_fasta_by_list.pl" -i "$genome_assembly" \
        -l "$prefix.assembly.chrMT.list" -m normal -o "$prefix.assembly.mitochondrial_genome.fa"
    "$perl_bin" "$LRSDAY_HOME/scripts/tidy_fasta.pl" -i "$prefix.assembly.mitochondrial_genome.fa" \
        -o "$prefix.assembly.mitochondrial_genome.tidy.fa"
    mkdir mfannot_tmp
    "$mfannot_dir/mfannot" --genetic "$mito_genetic_code" \
        --outputfile "$prefix.mitochondrial_genome.mfannot.out.txt" \
        --logfile "$prefix.mitochondrial_genome.mfannot.log" --T "$(pwd -P)/mfannot_tmp" \
        "$prefix.assembly.mitochondrial_genome.tidy.fa"
    "$trnascan_dir/tRNAscan-SE" -D -g "$trnascan_dir/../gcode.ystmito" \
        "$prefix.assembly.mitochondrial_genome.tidy.fa" -o "$prefix.assembly.mitochondrial_genome.trnascan.out.txt"
    "$perl_bin" "$LRSDAY_HOME/scripts/mfannot2gff3.pl" -mfannot_out "$prefix.mitochondrial_genome.mfannot.out.txt" \
        -trnascan_out "$prefix.assembly.mitochondrial_genome.trnascan.out.txt" \
        -o "$prefix.mitochondrial_genome.pre_sort.gff3" -m lite -t "$prefix"
    "$perl_bin" "$LRSDAY_HOME/scripts/sort_gff3.pl" -i "$prefix.mitochondrial_genome.pre_sort.gff3" \
        -t "$prefix" -o "$prefix.mitochondrial_genome.gff3" -r "$prefix.assembly.mitochondrial_genome.tidy.fa"
    "$perl_bin" "$LRSDAY_HOME/scripts/extract_cds_from_tidy_gff3.pl" -r "$prefix.assembly.mitochondrial_genome.tidy.fa" \
        -g "$prefix.mitochondrial_genome.gff3" -o "$prefix.mitochondrial_genome.cds.fa"
    "$perl_bin" "$LRSDAY_HOME/scripts/cds2protein.pl" -i "$prefix.mitochondrial_genome.cds.fa" \
        -t "$mito_genetic_code" -p "$prefix.mitochondrial_genome"
    "$perl_bin" "$LRSDAY_HOME/scripts/prepare_PoFFgff_simple.pl" -i "$prefix.mitochondrial_genome.gff3" \
        -o "$prefix.mitochondrial_genome.PoFF.gff"
    "$perl_bin" "$LRSDAY_HOME/scripts/prepare_PoFFfaa_simple.pl" -i "$prefix.mitochondrial_genome.trimmed_cds.fa" \
        -o "$prefix.mitochondrial_genome.PoFF.ffn"
    "$perl_bin" "$LRSDAY_HOME/scripts/prepare_PoFFfaa_simple.pl" -i "$prefix.mitochondrial_genome.pep.fa" \
        -o "$prefix.mitochondrial_genome.PoFF.faa"
)

annotate_x_elements() (
    prepare_nuclear_genome
    feature_type=X_element
    "$hmmer_dir/nhmmer" -E 1 --tblout "$prefix.$feature_type.nhmmer.out" \
        "$x_hmm_query" "$prefix.assembly.nuclear_genome.tidy.fa"
    "$perl_bin" "$LRSDAY_HOME/scripts/nhmer2seq.pl" -r "$prefix.assembly.nuclear_genome.tidy.fa" \
        -i "$prefix.$feature_type.nhmmer.out" -e 0.0001 -p "$prefix" -ft "$feature_type" -l "$x_cutoff"
    "$perl_bin" "$LRSDAY_HOME/scripts/tidy_maker_gff3.pl" -i "$prefix.$feature_type.raw.gff3" \
        -r "$prefix.assembly.nuclear_genome.tidy.fa" -o "$prefix.nuclear_genome.$feature_type.gff3" -t "$prefix"
    "$perl_bin" "$LRSDAY_HOME/scripts/gff2seq_simple.pl" -r "$prefix.assembly.nuclear_genome.tidy.fa" \
        -g "$prefix.nuclear_genome.$feature_type.gff3" -o "$prefix.nuclear_genome.$feature_type.fa"
    if [[ -s $prefix.nuclear_genome.$feature_type.fa ]]; then
        "$muscle_dir/muscle" -in "$prefix.nuclear_genome.$feature_type.fa" -out "$prefix.nuclear_genome.$feature_type.aln.fa"
    fi
)

annotate_y_elements() (
    prepare_nuclear_genome
    feature_type=Y_prime_element
    "$ucsc_dir/blat" -maxIntron=1000 "$prefix.assembly.nuclear_genome.tidy.fa" "$y_query" "$prefix.$feature_type.blat.psl"
    "$ucsc_dir/pslCDnaFilter" -minId=0.9 -minAlnSize=1000 -bestOverlap -filterWeirdOverlapped \
        "$prefix.$feature_type.blat.psl" "$prefix.$feature_type.blat.filtered.by_query.psl"
    "$perl_bin" "$LRSDAY_HOME/scripts/select_best_nonoverlapping_psl.pl" \
        -i "$prefix.$feature_type.blat.filtered.by_query.psl" -o "$prefix.$feature_type.blat.filtered.psl"
    "$ucsc_dir/pslScore" "$prefix.$feature_type.blat.filtered.psl" | sort -nk5 -r > "$prefix.$feature_type.blat.filtered.pslScore.out"
    "$perl_bin" "$LRSDAY_HOME/scripts/psl2gff3.pl" -i "$prefix.$feature_type.blat.filtered.psl" \
        -o "$prefix.$feature_type.raw.gff3" -ft "$feature_type" -t "$prefix" \
        -r "$prefix.assembly.nuclear_genome.tidy.fa" -l "$y_cutoff" --query_as_parent --query_as_feature_suffix
    "$perl_bin" "$LRSDAY_HOME/scripts/tidy_maker_gff3.pl" -i "$prefix.$feature_type.raw.gff3" \
        -r "$prefix.assembly.nuclear_genome.tidy.fa" -o "$prefix.nuclear_genome.$feature_type.gff3" -t "$prefix" --preserve_parent
    "$perl_bin" "$LRSDAY_HOME/scripts/gff2seq_simple.pl" -r "$prefix.assembly.nuclear_genome.tidy.fa" \
        -g "$prefix.nuclear_genome.$feature_type.gff3" -o "$prefix.nuclear_genome.$feature_type.fa"
    if [[ -s $prefix.nuclear_genome.$feature_type.fa ]]; then
        "$muscle_dir/muscle" -in "$prefix.nuclear_genome.$feature_type.fa" -out "$prefix.nuclear_genome.$feature_type.aln.fa"
    fi
)

map_orthology() (
    cp -- "$ref_poff_faa" "$prefix.lrsday.ref.PoFF.faa"
    cp -- "$ref_poff_gff" "$prefix.lrsday.ref.PoFF.gff"
    for compartment in nuclear mitochondrial; do
        if [[ $compartment == mitochondrial && $annotate_mito == no ]]; then
            continue
        fi
        input_dir="$work_dir/$compartment"
        query_faa="$prefix.lrsday.query.${compartment}_genome.PoFF.faa"
        query_gff="$prefix.lrsday.query.${compartment}_genome.PoFF.gff"
        cp -- "$input_dir/$prefix.${compartment}_genome.PoFF.faa" "$query_faa"
        cp -- "$input_dir/$prefix.${compartment}_genome.PoFF.gff" "$query_gff"
        # Empty protein sets are possible when all models are pseudogenes.
        if [[ -s $query_faa ]]; then
            "$proteinortho_dir/proteinortho" -cpus="$threads" -p="$proteinortho_search" \
                -binpath="$proteinortho_binpath" -force -singles -synteny -nograph \
                -project="$prefix.${compartment}_genome" "$query_faa" "$prefix.lrsday.ref.PoFF.faa"
            "$perl_bin" "$LRSDAY_HOME/scripts/update_gff3_by_proteinortho.pl" \
                -i "$input_dir/$prefix.${compartment}_genome.gff3" \
                -x "$prefix.${compartment}_genome.proteinortho.tsv" \
                -r "$prefix.lrsday.ref.PoFF.faa" -q "$query_faa" \
                -o "$prefix.${compartment}_genome.SGD_orthology_mapped.gff3"
        else
            echo "No $compartment proteins eligible for orthology; preserving annotation."
            cp -- "$input_dir/$prefix.${compartment}_genome.gff3" "$prefix.${compartment}_genome.SGD_orthology_mapped.gff3"
        fi
    done
)

annotate_transposable_elements() (
    prepare_nuclear_genome
    module_dir=$(pwd -P)
    ln -s -- "$prefix.assembly.nuclear_genome.tidy.fa" "$prefix.genome.fa"
    "$repeatmasker_dir/RepeatMasker" -pa "$threads" -lib "$te_library"  "$prefix.genome.fa"  -xsmall  -gff
    [[ -f $prefix.genome.fa.out ]] || die "RepeatMasker output is missing"
    if ! awk '$1 ~ /^[0-9]+$/ {found = 1} END {exit !found}' "$prefix.genome.fa.out"; then
        printf '##gff-version 3\n' > "$prefix.nuclear_genome.TE.gff3"
        echo "No RepeatMasker hits; skipping REannotate."
        exit 0
    fi
    reannotate_out="${prefix}_REannotate_out"
    mkdir -- "$reannotate_out"

    (
        cd -- "$reannotate_out"
        "$reannotate_dir/REannotate_longname" -g \
            -f "$LRSDAY_HOME/data/fuzzy_defragmentation.txt" \
            -k "$clustalw_dir/clustalw2" \
            -r 0.48764 \
            -d 10000 \
            -t "$module_dir/$prefix.genome.fa.out" \
            "$module_dir/$prefix.genome.fa"

        [[ -d REannotate_output ]] || {
            echo "REannotate output directory is missing: $reannotate_out/REannotate_output" >&2
            exit 1
        }
        shopt -s dotglob nullglob
        reannotate_files=(REannotate_output/*)
        ((${#reannotate_files[@]} > 0)) || {
            echo "REannotate output directory is empty: $reannotate_out/REannotate_output" >&2
            exit 1
        }
        mv -- "${reannotate_files[@]}" .
        rmdir -- REannotate_output
    )

    cd "$reannotate_out"

    "$perl_bin" "$LRSDAY_HOME/scripts/parse_REannotate_gff.pl" -o "$prefix.REannotate.raw.gff"
    mv "$prefix.REannotate.raw.gff" "$prefix.REannotate.gff"
    "$perl_bin" "$LRSDAY_HOME/scripts/parse_REannotate_out.pl" -i "$prefix.genome.fa.REannotation" -p "$prefix.TY_REannotate" -r "./../$prefix.genome.fa"

    awk '/^>/ && /TY1|TY2/ {sub(/^>/, ""); print}' "$prefix.TY_REannotate.complete.raw.fa" >"$prefix.TY_REannotate.complete.TY1TY2.raw.list"
    "$perl_bin" "$LRSDAY_HOME/scripts/select_fasta_by_list.pl" -i "$prefix.TY_REannotate.complete.raw.fa" -l "$prefix.TY_REannotate.complete.TY1TY2.raw.list"  -o "$prefix.TY_REannotate.complete.TY1TY2.raw.fa"

    awk '/^>/ && /TY1|TY2/ {sub(/^>/, ""); print}' "$prefix.TY_REannotate.truncated.raw.fa" >"$prefix.TY_REannotate.truncated.TY1TY2.raw.list"
    "$perl_bin" "$LRSDAY_HOME/scripts/select_fasta_by_list.pl" -i "$prefix.TY_REannotate.truncated.raw.fa" -l "$prefix.TY_REannotate.truncated.TY1TY2.raw.list"  -o "$prefix.TY_REannotate.truncated.TY1TY2.raw.fa"

    for i in TY3 TY4 TY5 TSU4
    do
        awk -v family="$i" '/^>/ && index($0, family) {sub(/^>/, ""); print}' "$prefix.TY_REannotate.complete.raw.fa"  >"$prefix.TY_REannotate.complete.$i.final.list"
        awk -v family="$i" '/^>/ && index($0, family) {sub(/^>/, ""); print}' "$prefix.TY_REannotate.truncated.raw.fa"  >"$prefix.TY_REannotate.truncated.$i.final.list"
    done


    TY2_query="$LRSDAY_HOME/data/TY2_specific_region.fa"


    db="$prefix.TY_REannotate.complete.TY1TY2.raw.fa"
    db_tag="complete_TY1TY2_db"
    if [ ! -s "$db" ]
    then
        echo "$db is empty, skip .."
        touch "$prefix.TY_REannotate.complete.TY1.final.list"
        touch "$prefix.TY_REannotate.complete.TY2.final.list"
    else
        "$blast_dir/makeblastdb"  -in "$db"  -dbtype nucl -title "$db_tag" -hash_index -out "$db_tag"
        "$blast_dir/blastn" -task blastn -query "$TY2_query" -num_threads "$threads" -db "$db_tag" -outfmt 7 >"$prefix.$db_tag.blastn.fmt7.out"
        "$perl_bin" "$LRSDAY_HOME/scripts/filter_blast_result.pl" -i "$prefix.$db_tag.blastn.fmt7.out" -pct_identity_cutoff 95 -aln_length_cutoff 500 -o "$prefix.$db_tag.blastn.fmt7.I95L500.out"
        awk -F '	' '!/^#/ && NF {print $2}' "$prefix.$db_tag.blastn.fmt7.I95L500.out"  > "$prefix.TY_REannotate.complete.TY2.list"
        comm -23 <(sort "$prefix.TY_REannotate.complete.TY1TY2.raw.list") <(sort "$prefix.TY_REannotate.complete.TY2.list") > "$prefix.TY_REannotate.complete.TY1.list"
        cat "$prefix.TY_REannotate.complete.TY1.list" | sed "s/TY2/TY1/g" >"$prefix.TY_REannotate.complete.TY1.final.list"
        cat "$prefix.TY_REannotate.complete.TY2.list" | sed "s/TY1/TY2/g" >"$prefix.TY_REannotate.complete.TY2.final.list"
    fi

    db="$prefix.TY_REannotate.truncated.TY1TY2.raw.fa"
    db_tag="truncated_TY1TY2_db"
    if [ ! -s "$db" ]
    then
        echo "$db is empty, skip .."
        touch "$prefix.TY_REannotate.truncated.TY1.final.list"
        touch "$prefix.TY_REannotate.truncated.TY2.final.list"
    else
        "$blast_dir/makeblastdb"  -in "$db"  -dbtype nucl -title "$db_tag" -hash_index -out "$db_tag"
        "$blast_dir/blastn" -task blastn -query "$TY2_query" -num_threads "$threads" -db "$db_tag" -outfmt 7 >"$prefix.$db_tag.blastn.fmt7.out"
        "$perl_bin" "$LRSDAY_HOME/scripts/filter_blast_result.pl" -i "$prefix.$db_tag.blastn.fmt7.out" -pct_identity_cutoff 95 -aln_length_cutoff 100 -o "$prefix.$db_tag.blastn.fmt7.I95L100.out"
        awk -F '	' '!/^#/ && NF {print $2}' "$prefix.$db_tag.blastn.fmt7.I95L100.out" > "$prefix.TY_REannotate.truncated.TY2.list"
        comm -23 <(sort "$prefix.TY_REannotate.truncated.TY1TY2.raw.list") <(sort "$prefix.TY_REannotate.truncated.TY2.list") > "$prefix.TY_REannotate.truncated.TY1.list"
        cat "$prefix.TY_REannotate.truncated.TY1.list" |sed "s/TY2/TY1/g" >"$prefix.TY_REannotate.truncated.TY1.final.list"
        cat "$prefix.TY_REannotate.truncated.TY2.list" |sed "s/TY1/TY2/g" >"$prefix.TY_REannotate.truncated.TY2.final.list"
    fi

    LTR_query="$prefix.TY_REannotate.soloLTR.raw.fa"
    db="$ltr_library"
    db_tag="soloLTR_db"
    if [ ! -s "$LTR_query" ]
    then
        echo "$LTR_query is empty, skip .."
        touch "$prefix.TY_soloLTR.refined.nr.gff"
    else
        "$blast_dir/makeblastdb" -in "$db" -dbtype nucl -title "$db_tag" -hash_index -out "$db_tag"
        "$blast_dir/blastn" -task blastn -query "$LTR_query" -num_threads "$threads" -db "$db_tag" -outfmt 7 >"$prefix.$db_tag.soloLTR.blastn.fmt7.out"
        "$perl_bin" "$LRSDAY_HOME/scripts/trim_soloLTR_by_blast.pl" -q "$LTR_query" -b  "$prefix.$db_tag.soloLTR.blastn.fmt7.out" -p "$prefix"  -i 75 -l 100
        "$bedtools_dir/bedtools" sort  -i  "$prefix.TY_REannotate.soloLTR.refined.gff" > "$prefix.TY_REannotate.soloLTR.refined.sorted.gff"
        "$perl_bin" "$LRSDAY_HOME/scripts/rm_overlap_features_from_gff_simple.pl"  -r "./../$prefix.genome.fa"  -i "$prefix.TY_REannotate.soloLTR.refined.sorted.gff" -o "$prefix.TY_soloLTR.refined.nr.gff"
    fi

    for i in TY1 TY2 TY3 TY4 TY5 TSU4
    do
        "$perl_bin" "$LRSDAY_HOME/scripts/TY_list2gff3.pl" -i "$prefix.TY_REannotate.complete.$i.final.list" -o "$prefix.TY_REannotate.complete.$i.final.gff" -t "$prefix"
        "$perl_bin" "$LRSDAY_HOME/scripts/TY_list2gff3.pl" -i "$prefix.TY_REannotate.truncated.$i.final.list" -o "$prefix.TY_REannotate.truncated.$i.final.gff" -t "$prefix"
    done

    cat "$prefix".TY_REannotate.*.final.gff > "$prefix.TY.complete_plus_truncated.final.gff"

    "$bedtools_dir/bedtools" sort -i "$prefix.TY.complete_plus_truncated.final.gff" > "$prefix.TY.complete_plus_truncated.final.sorted.gff"
    "$bedtools_dir/bedtools" intersect -v -a "$prefix.TY_soloLTR.refined.nr.gff" -b "$prefix.TY.complete_plus_truncated.final.sorted.gff"  >"$prefix.TY.soloLTR.final.gff"

    cat "$prefix.TY.complete_plus_truncated.final.gff" "$prefix.TY.soloLTR.final.gff" > "$prefix.TY.all.final.gff"

    "$perl_bin" "$LRSDAY_HOME/scripts/tidy_TE_gff3.pl" -r "./../$prefix.genome.fa" -i "$prefix.TY.all.final.gff" -o "$prefix.nuclear_genome.TE.raw.gff3" -t "$prefix"
    "$perl_bin" "$LRSDAY_HOME/scripts/adjust_TY_annotation_for_gff3.pl" -i "$prefix.nuclear_genome.TE.raw.gff3" -o "./../$prefix.nuclear_genome.TE.gff3"
)

run_stage() {
    local stage=$1 function_name=$2
    mkdir -- "$work_dir/$stage"
    printf '\n[%s] START %s\n' "$(date '+%Y-%m-%dT%H:%M:%S%z')" "$stage"
    # Invoke as a plain command, never inside an if/|| that disables errexit
    # throughout Bash functions. A failing stage must stop publication.
    (cd -- "$work_dir/$stage"; "$function_name")
    printf '[%s] END %s\n' "$(date '+%Y-%m-%dT%H:%M:%S%z')" "$stage"
}

validate_perl_environment() (
    printf 'Perl executable: %s\nPERL5LIB: %s\n' "$perl_bin" "${PERL5LIB:-}"
    "$perl_bin" -MConfig -MEncode -MGetopt::Long -e \
        'printf "Perl version: %s; architecture: %s; Encode: %s\n", $], $Config{archname}, $INC{"Encode.pm"};' ||
        die "Perl cannot load its required modules. Put the Perl used to build the LRSDAY CPAN tree on PATH, or rebuild that tree for the selected Perl. Do not mix Perl versions through PERL5LIB."
)

run_annotation() {
    run_stage environment validate_perl_environment
    run_stage centromere annotate_centromeres
    run_stage nuclear annotate_nuclear_genes
    if [[ $annotate_mito == yes ]]; then
        run_stage mitochondrial annotate_mitochondrial_genes
    else
        echo "Mitochondrial annotation skipped (disabled or no matching contig)."
    fi
    run_stage te annotate_transposable_elements
    run_stage x annotate_x_elements
    run_stage y annotate_y_elements
    run_stage orthology map_orthology
    local gff_inputs=(
        "$work_dir/centromere/$prefix.nuclear_genome.centromere.gff3"
        "$work_dir/te/$prefix.nuclear_genome.TE.gff3"
        "$work_dir/x/$prefix.nuclear_genome.X_element.gff3"
        "$work_dir/y/$prefix.nuclear_genome.Y_prime_element.gff3"
        "$work_dir/orthology/$prefix.nuclear_genome.SGD_orthology_mapped.gff3"
    )
    mkdir -- "$work_dir/final"
    cd -- "$work_dir/final"
    cp -- "$work_dir/nuclear/$prefix.assembly.chrMT.list" "$work_dir/final/$prefix.assembly.chrMT.list"
    cp -- "$work_dir/nuclear/$prefix.assembly.nuclear_genome.tidy.fa" "$work_dir/final/$prefix.nuclear_genome.tidy.fa"
    python3 "$LRSDAY_HOME/scripts/integrate_annotation_gff3.py" \
        --genome "$work_dir/final/$prefix.nuclear_genome.tidy.fa" \
        --output "$work_dir/final/$prefix.nuclear_genome.tidy.gff3" \
        --cds-output "$work_dir/final/$prefix.nuclear_genome.tidy.cds.fa" "${gff_inputs[@]}"
    "$perl_bin" "$LRSDAY_HOME/scripts/cds2protein.pl" \
        -i "$work_dir/final/$prefix.nuclear_genome.tidy.cds.fa" \
        -p "$work_dir/final/$prefix.nuclear_genome.tidy" -t 1
    if [[ $has_mito == yes ]]; then
        # Module 15 retains the mitochondrial FASTA even without annotation.
        "$perl_bin" "$LRSDAY_HOME/scripts/select_fasta_by_list.pl" -i "$genome_assembly" \
            -l "$work_dir/final/$prefix.assembly.chrMT.list" -m normal -o "$work_dir/final/mitochondrial.fa"
        "$perl_bin" "$LRSDAY_HOME/scripts/tidy_fasta.pl" -i "$work_dir/final/mitochondrial.fa" \
            -o "$work_dir/final/$prefix.mitochondrial_genome.tidy.fa"
    fi
    if [[ $annotate_mito == yes ]]; then
        gff_inputs+=("$work_dir/orthology/$prefix.mitochondrial_genome.SGD_orthology_mapped.gff3")
        python3 "$LRSDAY_HOME/scripts/integrate_annotation_gff3.py" \
            --genome "$work_dir/final/$prefix.mitochondrial_genome.tidy.fa" \
            --output "$work_dir/final/$prefix.mitochondrial_genome.tidy.gff3" \
            --cds-output "$work_dir/final/$prefix.mitochondrial_genome.tidy.cds.fa" \
            "$work_dir/orthology/$prefix.mitochondrial_genome.SGD_orthology_mapped.gff3"
        "$perl_bin" "$LRSDAY_HOME/scripts/cds2protein.pl" \
            -i "$work_dir/final/$prefix.mitochondrial_genome.tidy.cds.fa" \
            -p "$work_dir/final/$prefix.mitochondrial_genome.tidy" -t "$mito_genetic_code"
    fi
    python3 "$LRSDAY_HOME/scripts/integrate_annotation_gff3.py" \
        --genome "$genome_assembly" --output "$work_dir/final/$prefix.annotation.gff3" "${gff_inputs[@]}"
    local filename
    for filename in "${final_outputs[@]}"; do
        [[ -f $work_dir/final/$filename && -r $work_dir/final/$filename ]] || die "final output missing: $filename"
        case $filename in
            *.tidy.cds.fa|*.tidy.trimmed_cds.fa|*.tidy.pep.fa|*.tidy.trimmed_cds.log|*.tidy.manual_check.list)
                ;; # No coding models or no translation warnings is valid.
            *) validate_file "final output" "$work_dir/final/$filename" ;;
        esac
    done
    local compartment
    for compartment in nuclear mitochondrial; do
        filename="$work_dir/final/$prefix.${compartment}_genome.tidy"
        if [[ -s $filename.cds.fa ]]; then
            validate_fasta "final CDS" "$filename.cds.fa"
            validate_fasta "final trimmed CDS" "$filename.trimmed_cds.fa"
            validate_fasta "final proteins" "$filename.pep.fa"
        fi
    done
}

cleanup_annotation() {
    local status=$?
    trap - EXIT
    if [[ -n ${work_dir:-} && -d $work_dir ]]; then
        if [[ $status == 0 ]]; then
            # The prefix lock is still held. Remove this run and earlier failed
            # work for exactly this prefix, without following directory symlinks.
            python3 - "$output_dir" "$prefix" <<'PY' || status=$?
import os
import re
import shutil
import sys

output_dir, prefix = sys.argv[1:]
owned_name = re.compile(r"\." + re.escape(prefix) + r"\.aa\.annotation\.work\.[A-Za-z0-9]{6}")
with os.scandir(output_dir) as entries:
    owned_dirs = [entry.path for entry in entries
                  if owned_name.fullmatch(entry.name) and entry.is_dir(follow_symlinks=False)]
for path in owned_dirs:
    shutil.rmtree(path)
PY
            if [[ $status != 0 ]]; then
                echo "Final outputs published, but temporary-work cleanup failed: $output_dir" >&2
            fi
        else
            if [[ ${publication_started:-no} == yes ]]; then
                echo "Publication failed; final outputs may be incomplete. Diagnostic work: $work_dir" >&2
            else
                echo "Annotation failed; previous final outputs preserved. Diagnostic work: $work_dir" >&2
            fi
        fi
    fi
    rmdir -- "$annotation_lock" || status=$?
    exit "$status"
}

main() {
    if [[ ${1:-} == --help || ${1:-} == -h ]]; then
        usage
        exit 0
    fi
    (( $# >= 2 && $# <= 5 )) || { usage >&2; exit 2; }
    prefix=$1
    genome_assembly=$2
    chrMT_tag=${3:-chrMT}
    threads=${4:-8}
    eviann_rounds=${5-${EVIANN_ROUNDS-1}}
    [[ $prefix =~ ^[A-Za-z0-9_][A-Za-z0-9_.]*$ ]] || die "prefix must start with a letter, number, or underscore and contain only letters, numbers, underscores, and dots"
    [[ $threads =~ ^[1-9][0-9]*$ ]] || die "threads must be a positive integer"
    [[ $eviann_rounds =~ ^[123]$ ]] || die "EVIANN_ROUNDS must be 1, 2, or 3"
    validate_file "genome assembly" "$genome_assembly"
    genome_assembly=$(absolute_path "$genome_assembly")
    local script_dir
    script_dir=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)
    LRSDAY_HOME=${LRSDAY_HOME:-$(cd -- "$script_dir/../.." && pwd -P)}
    LRSDAY_HOME=$(cd -- "$LRSDAY_HOME" && pwd -P)
    [[ -f $LRSDAY_HOME/env.sh ]] || die "LRSDAY env.sh is missing: $LRSDAY_HOME/env.sh"
    # Legacy env.sh files may reference unset variables such as PERL5LIB.
    set +u
    source "$LRSDAY_HOME/env.sh"
    set -u
    LRSDAY_HOME=$(cd -- "$LRSDAY_HOME" && pwd -P)
    # This module selects Perl from the loaded environment, including its
    # EviAnn child; ignore interpreter overrides inherited from other modules.
    unset PERL_BIN
    perl_bin=$(command -v perl) || die "Perl is unavailable on PATH"
    [[ -x $perl_bin ]] || die "Perl on PATH is not executable: $perl_bin"
    perl_bin=$(absolute_path "$perl_bin")
    include_mito=${INCLUDE_MITO:-yes}
    mito_genetic_code=${MITO_GENETIC_CODE:-3}
    proteinortho_search=${PROTEINORTHO_SEARCH:-diamond}
    x_cutoff=${X_COMPLETENESS_CUTOFF:-300}
    y_cutoff=${Y_COMPLETENESS_CUTOFF:-3500}
    [[ $include_mito == yes || $include_mito == no ]] || die "INCLUDE_MITO must be yes or no"
    [[ $mito_genetic_code =~ ^[1-9][0-9]*$ ]] || die "MITO_GENETIC_CODE must be a positive integer"
    [[ $x_cutoff =~ ^[0-9]+$ && $y_cutoff =~ ^[0-9]+$ ]] || die "completeness cutoffs must be nonnegative integers"
    case $proteinortho_search in
        diamond) proteinortho_binpath=${diamond_dir:?env.sh must define diamond_dir} ;;
        blastp) proteinortho_binpath=${blast_dir:?env.sh must define blast_dir} ;;
        *) die "PROTEINORTHO_SEARCH must be diamond or blastp" ;;
    esac
    centromere_query=${CENTROMERE_QUERY:-$LRSDAY_HOME/data/S288C.centromere.fa}
    transcript_evidence=${TRANSCRIPT_EVIDENCE:-$LRSDAY_HOME/data/SGDref.PoFF.ffn}
    protein_evidence=${PROTEIN_EVIDENCE:-$LRSDAY_HOME/data/Proteome_DB_for_annotation.CDhit_I95.fa}
    te_library=${TE_LIBRARY:-$LRSDAY_HOME/data/TE_lib.v20221221.tidy.fa}
    ltr_library=${LTR_LIBRARY:-$LRSDAY_HOME/data/TE_lib.v20221221.LTRonly.tidy.fa}
    x_hmm_query=${X_HMM_QUERY:-$LRSDAY_HOME/data/S288C.X_element.hmm}
    y_query=${Y_QUERY:-$LRSDAY_HOME/data/Yprime12clusters_header-renamed.fasta}
    ref_poff_faa=${REF_POFF_FAA:-$LRSDAY_HOME/data/SGDref.PoFF.faa}
    ref_poff_gff=${REF_POFF_GFF:-$LRSDAY_HOME/data/SGDref.PoFF.gff}
    local reference_var
    for reference_var in centromere_query transcript_evidence protein_evidence \
        te_library ltr_library x_hmm_query y_query ref_poff_faa ref_poff_gff; do
        validate_file "$reference_var" "${!reference_var}"
        printf -v "$reference_var" '%s' "$(absolute_path "${!reference_var}")"
    done
    command -v python3 >/dev/null || die "Python 3 is unavailable"
    [[ -f $LRSDAY_HOME/scripts/integrate_annotation_gff3.py ]] || die "install the annotation integration helper"
    output_dir=${OUTPUT_DIR:-$script_dir}
    mkdir -p -- "$output_dir"
    output_dir=$(cd -- "$output_dir" && pwd -P)
    [[ ! -d $output_dir/$prefix.annotation.gff3 ]] || die "final GFF3 destination is a directory"
    log_dir=${LOG_DIR:-$output_dir}
    mkdir -p -- "$log_dir"
    log_dir=$(cd -- "$log_dir" && pwd -P)
    [[ ! -L $log_dir/$prefix.annotation.log && ! -d $log_dir/$prefix.annotation.log ]] || die "log destination must be a regular file"
    annotation_lock="$output_dir/.$prefix.aa.annotation.lock"
    mkdir -- "$annotation_lock" || die "another run may be active, or a stale lock exists: $annotation_lock"
    work_dir=
    trap cleanup_annotation EXIT
    trap 'exit 129' HUP
    trap 'exit 130' INT
    trap 'exit 131' QUIT
    trap 'exit 143' TERM
    work_dir=$(mktemp -d "$output_dir/.$prefix.aa.annotation.work.XXXXXX")
    # A private copy keeps legacy helpers on simple local filenames, preserves
    # original FASTA headers, and makes every generated file cleanup-owned.
    cp -- "$genome_assembly" "$work_dir/$prefix.assembly.fa"
    genome_assembly="$work_dir/$prefix.assembly.fa"
    has_mito=no
    if awk -v tags="$chrMT_tag" '
        BEGIN {n = split(tags, names, ";"); for (i = 1; i <= n; i++) wanted[names[i]] = 1}
        /^>/ {id = substr($1, 2); if (id in wanted) found = 1}
        END {exit !found}
    ' "$genome_assembly"; then
        has_mito=yes
    fi
    annotate_mito=no
    [[ $has_mito == no || $include_mito == no ]] || annotate_mito=yes
    final_outputs=("$prefix.assembly.chrMT.list")
    local compartment suffix filename
    for compartment in nuclear mitochondrial; do
        for suffix in fa gff3 cds.fa trimmed_cds.fa pep.fa trimmed_cds.log manual_check.list; do
            filename="$prefix.${compartment}_genome.tidy.$suffix"
            [[ ! -d $output_dir/$filename ]] || die "final output destination is a directory: $filename"
            if [[ $compartment == nuclear || $annotate_mito == yes || ( $has_mito == yes && $suffix == fa ) ]]; then
                final_outputs+=("$filename")
            fi
        done
    done
    [[ ! -d $output_dir/$prefix.assembly.chrMT.list ]] || die "chrMT list destination is a directory"
    final_outputs+=("$prefix.annotation.gff3")
    # pipefail propagates stage/tool failures and logging failures. Append keeps
    # evidence from previous failed invocations while removing scratch on success.
    run_annotation 2>&1 | tee -a "$log_dir/$prefix.annotation.log"
    publication_started=yes
    for filename in "${final_outputs[@]}"; do
        mv -f -- "$work_dir/final/$filename" "$output_dir/$filename"
    done
    # Remove only obsolete mitochondrial exports owned by this prefix.
    for suffix in fa gff3 cds.fa trimmed_cds.fa pep.fa trimmed_cds.log manual_check.list; do
        if [[ $annotate_mito == no && ( $has_mito == no || $suffix != fa ) ]]; then
            rm -f -- "$output_dir/$prefix.mitochondrial_genome.tidy.$suffix"
        fi
    done
    printf 'Final annotation: %s\n' "$output_dir/$prefix.annotation.gff3"
}

if [[ ${BASH_SOURCE[0]} == "$0" ]]; then
    main "$@"
fi
