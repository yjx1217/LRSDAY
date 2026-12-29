#!/bin/bash
set -e -o pipefail
##########################################
# load environment variables
source ./../../env.sh
PATH=$gnuplot_dir:$PATH

###########################################
# set project-specific variables
prefix="CPG_1a" # The file name prefix (only allowing strings of alphabetical letters, numbers, and underscores) for the processing sample. Default = "CPG_1a" for the testing example.         

long_reads="./../00.Long_Reads/$prefix.filtlong.fastq.gz" # The file path of the long reads file (in fastq or fastq.gz format).
long_reads_type="nanopore-raw" # The long reads data type. Use "pacbio-raw" or "pacbio-corrected" or "pacbio-hifi" or "nanopore-raw" or "nanopore-corrected" or "nanopore-hq" (QV20 reads). Default = "nanopore-raw" for the testing example.
genome_size="12.5m" # The estimated genome size with the format of <number>[g|m|k], e.g. 12.5m for 12.5 Mb. Default = "12.5m".
assembler="canu" # The long-read assembler to use. Use "canu" or "flye" or "hifiasm" or "wtdbg2" or "smartdenovo" or "shasta" or "canu-flye" or "canu-wtdbg2" or "canu-smartdenovo" or "canu-shasta". For "canu-flye", "canu-wtdbg2", "canu-smartdenovo", or "canu-shasta", the assembler canu is used first to generate error-corrected reads from the raw reads and then the assembler flye/wtdbg2/smartdenovo/shasta is used to assemble the genome. Default = "canu".
customized_canu_parameters="" # When assembler="canu" or "canu-flye", "canu-wtdbg2", "canu-smartdenovo", or "canu-shasta", users can set customized Canu assembly parameters here when needed. If users want to keep Canu's default parameters or when other assembler is used, simply leave it empty like customized_canu_parameters="". For example users could set customized_canu_parameters="correctedErrorRate=0.04" for high coverage (>60X) PacBio data and customized_canu_parameters="overlapper=mhap;utgReAlign=true" for high coverage (>60X) Nanopore data to improve the assembly speed. When assembling genomes with high heterozygosity, you can could set customized_canu_parameters="corOutCoverage=200;batOptions=-dg 3 -db 3 -dr 1 -ca 500 -cp 50" to avoid collasping haplotypes. As shown in these examples, more than one customized parameters can be set here as long as they are separeted by a semicolon and contained in a pair of double quotes (e.g. customized_canu_parameters="option1=XXX;option2=YYY;option3=ZZZ"). Please consult Canu's manual "http://canu.readthedocs.io/en/latest/faq.html#what-parameters-can-i-tweak" for advanced customization settings. Default = "" for the testing example.
ploidy="haploid" # Ploidy mode when assembler="hifiasm": use "haploid" (adds -l0 to disable purge_dups) or "diploid" (phased hap1/hap2 + primary with optional auto --hom-cov retry). Default = "haploid".
customized_hifiasm_parameters="" # When assembler="hifiasm", optional space-separated extra hifiasm flags (e.g. "--hom-cov 80" or "-s 0.55"). Leave empty for defaults. Default = "".
hifiasm_auto_hom_cov_retry="yes" # When assembler="hifiasm" and ploidy="diploid", automatically retry with --hom-cov <peak_hom> if purge_dups hom_cov collapses below hifiasm_hom_cov_retry_ratio * peak_hom (skipped when --hom-cov is explicitly set in customized_hifiasm_parameters). Use "yes" or "no". Default = "yes".
hifiasm_hom_cov_retry_ratio="0.65" # Threshold ratio (purge_hom_cov / peak_hom) triggering diploid --hom-cov auto-retry when assembler="hifiasm". Default = "0.65".
threads=8 # The number of threads to use. Default = 8.
vcf="yes" # Use "yes" if prefer to have vcf file generated to show SNP and INDEL differences between the assembled genome and the reference genome for their uniquely alignable regions. Otherwise use "no". Default = "yes".
dotplot="yes" # Use "yes" if prefer to plot genome-wide dotplot based on the comparison with the reference genome below. Otherwise use "no". Default = "yes".

canu_triobinning_mode="no" # Whether to use Canu's TrioBinning pipeline when assembler=canu. Default = "no".
if [[ "$canu_triobinning_mode" == "no" ]]
then
    ref_genome_raw="./../00.Reference_Genome/S288C.ASM205763v1.fa" # The file path of the raw reference genome. This is only needed when the option "dotplot" or "vcf" has been set as "yes".
else
    parent1_tag="Parent1" # The name tag for parent1. Default = "Parent1".
    parent1_short_reads="./../00.Short_Reads/$parent1_tag.fq.gz" # The relative path to Illumina reads of parent1 of the long-read sequenced hybrid. This is only needed when the "canu_triobinning_mode" option has been set as "yes". You can combine the R1 and R2 reads into a single fastq file here.
    parent1_ref_genome_raw="./../00.Reference_Genome/$parent1_tag.genome.raw.fa" # The relative path to the reference genome of parent1 of the hybrid. This is only needed when the options "canu_triobinning_mode" and "dotplot" (or "canu_triobinning_mode" and "vcf") have been set as "yes". When not available, it can be set to a general reference genome of the organism. 

    parent2_tag="Parent2" # The name tag for parent2. Default = "Parent2".
    parent2_short_reads="./../00.Short_Reads/$parent2_tag.fq.gz" # The relative path to Illumina reads of parent2 of the long-read sequenced hybrid. This is only needed when the "canu_triobinning_mode" option has been set as "yes". You can combine the R1 and R2 reads into a single fastq file here.
    parent2_ref_genome_raw="./../00.Reference_Genome/$parent2_tag.genome.raw.fa" # The relative path to the reference genome of parent1 of the hybrid. This is only needed when the options "canu_triobinning_mode" and "dotplot" (or "canu_triobinning_mode" and "vcf") have been set as "yes". When not available, it can be set to a general reference genome of the organism. 
fi

debug="no" # Use "yes" if prefer to keep intermediate files. Otherwise use "no". Default = "no".

###########################################
# process the pipeline

# check project-specific variables
if [[ $vcf == "yes" || $dotplot == "yes" ]]
then
    if [[ $canu_triobinning_mode == "no" ]]
    then
	# check if ref_genome_raw has been defined
	if [[ -z "$ref_genome_raw" ]]
	then
	    echo "The vcf and doptlot outputs require the variable ref_genome_raw be defined!"
	    echo "Please define this variable in the script; Please delete all the old output files and directories; and re-run this step!"
	    echo "Script exit!"
	    echo ""
	    exit
	elif [[ ! -f $ref_genome_raw ]]
	then
	    echo "The vcf and doptlot outputs require the $ref_genome_raw as defined with the variable \"ref_genome raw\" but this file cannot be found!"
	    echo "Please make sure that this file truly exists; Please delete all the old output files and directories; and re-run this step!"
	    echo "Script exit!"
	    echo ""
	    exit
	else
	    cp $ref_genome_raw ref_genome.fa
	fi
    else
	# check if parent1_ref_genome_raw and parent2_ref_genome_raw have been defined   
	if [[ -z "$parent1_ref_genome_raw" ]]
	then
	    echo "The vcf and doptlot outputs require the variable parent1_ref_genome_raw to be defined when canu_triobinning_mode=\"yes\"!"
	    echo "Please define this variable in the script; Please delete all the old output files and directories; and re-run this step!"
	    echo "Script exit!"
	    echo ""
	    exit
	elif [[ ! -f $parent1_ref_genome_raw ]]
	then
	    echo "The vcf and doptlot outputs require the $parent1_ref_genome_raw as defined with the variable \"parent1_ref_genome raw\" but this file cannot be found!"
	    echo "Please make sure that this file truly exists; Please delete all the old output files and directories; and re-run this step!"
	    echo "Script exit!"
	    echo ""
	    exit
	else
	    cp $parent1_ref_genome_raw parent1.ref_genome.raw.fa
	    sed -e "s/>/>${parent1_tag}_/g"  < parent1.ref_genome.raw.fa >  parent1.ref_genome.fa
	    if [[ "$debug" == "no" ]]
	    then
		rm parent1.ref_genome.raw.fa
	    fi
	    
	fi
	
	if [[ -z "$parent2_ref_genome_raw" ]]
	then
	    echo "The vcf and doptlot outputs require the variable parent2_ref_genome_raw to be defined when canu_triobinning_mode=\"yes\"!"
	    echo "Please define this variable in the script; Please delete all the old output files and directories; and re-run this step!"
	    echo "Script exit!"
	    echo ""
	    exit
	elif [[ ! -f $parent2_ref_genome_raw ]]
	then
	    echo "The vcf and doptlot outputs require the $parent2_ref_genome_raw as defined with the variable \"parent2_ref_genome raw\" but this file cannot be found!"
	    echo "Please make sure that this file truly exists; Please delete all the old output files and directories; and re-run this step!"
	    echo "Script exit!"
	    echo ""
	    exit
	else
	    cp $parent2_ref_genome_raw parent2.ref_genome.raw.fa
	    sed -e "s/>/>${parent2_tag}_/g"  < parent2.ref_genome.raw.fa >  parent2.ref_genome.fa 
	    if [[ "$debug" == "no" ]]
	    then
		rm parent2.ref_genome.raw.fa
	    fi
	fi
	cat parent1.ref_genome.fa parent2.ref_genome.fa > ref_genome.fa
    fi
fi

gfa_to_fasta() {
    local gfa="$1"
    local fasta="$2"
    if [[ ! -s "$gfa" ]]
    then
        echo "ERROR: expected GFA not found or empty: ${gfa}" >&2
        exit 1
    fi
    awk '/^S/{print ">"$2"\n"$3}' "$gfa" > "$fasta"
    if [[ ! -s "$fasta" ]] || ! grep -q "^>" "$fasta"
    then
        echo "ERROR: extracted FASTA is empty or invalid: ${fasta}" >&2
        exit 1
    fi
}

out_dir=${prefix}_${assembler}_out

if [[ "$assembler" == "canu" ]]
then
    OLDIFS=$IFS;
    IFS=";"
    customized_canu_parameters_array=($customized_canu_parameters)
    IFS=$OLDIFS;
    printf "%s\n" "${customized_canu_parameters_array[@]}" > $prefix.customized_canu_parameters.spec
    if [[ $canu_triobinning_mode == "no" ]]
    then
	$canu_dir/canu -p $prefix -d $out_dir \
	    -s $prefix.customized_canu_parameters.spec \
	    useGrid=false \
	    maxThreads=$threads \
	    genomeSize=$genome_size \
	    gnuplot=$gnuplot_dir/gnuplot \
	    -${long_reads_type} $long_reads 
	mv $prefix.customized_canu_parameters.spec ./$out_dir/
	perl $LRSDAY_HOME/scripts/simplify_seq_name.pl -i $out_dir/$prefix.contigs.fasta -o $prefix.assembly.$assembler.fa
    else
	$canu_dir/canu -p $prefix -d $out_dir \
            -s $prefix.customized_canu_parameters.spec \
            useGrid=false \
            maxThreads=$threads \
            genomeSize=$genome_size \
            gnuplot=$gnuplot_dir/gnuplot \
            -${long_reads_type} $long_reads \
	    -haplotype1 $parent1_short_reads \
	    -haplotype2 $parent2_short_reads 
	mv $prefix.customized_canu_parameters.spec ./$out_dir/
	perl $LRSDAY_HOME/scripts/simplify_seq_name.pl -i $out_dir/${prefix}-haplotype1/${prefix}-haplotype1.contigs.fasta -o $prefix.haplotype1.assembly.$assembler.raw.fa
	sed -e "s/>/>${parent1_tag}_/g" < $prefix.haplotype1.assembly.$assembler.raw.fa > $prefix.haplotype1.assembly.$assembler.fa
	perl $LRSDAY_HOME/scripts/simplify_seq_name.pl -i $out_dir/${prefix}-haplotype2/${prefix}-haplotype2.contigs.fasta -o $prefix.haplotype2.assembly.$assembler.raw.fa
	sed -e "s/>/>${parent2_tag}_/g" < $prefix.haplotype2.assembly.$assembler.raw.fa > $prefix.haplotype2.assembly.$assembler.fa
	cat $prefix.haplotype1.assembly.$assembler.fa $prefix.haplotype2.assembly.$assembler.fa > $prefix.assembly.$assembler.fa
	if [[ "$debug" == "no" ]]
	then
	    rm $prefix.haplotype1.assembly.$assembler.raw.fa
	    rm $prefix.haplotype2.assembly.$assembler.raw.fa
	fi
    fi
elif [[ "$assembler" == "flye" ]]
then
    if [[ "$long_reads_type" == "pacbio-raw" ]]
    then
	long_reads_type="pacbio-raw"
    elif [[ "$long_reads_type" == "pacbio-corrected" ]]
    then
	long_reads_type="pacbio-corr"
    elif [[ "$long_reads_type" == "pacbio-hifi" ]]
    then
	long_reads_type="pacbio-hifi"
    elif [[ "$long_reads_type" == "nanopore-raw" ]]
    then
        long_reads_type="nano-raw"
    elif [[ "$long_reads_type" == "nanopore-corrected" ]]
    then
        long_reads_type="nano-corr"
    elif [[ "$long_reads_type" == "nanopore-hq" ]]
    then
        long_reads_type="nano-hq"
    fi
    source $miniconda3_dir/activate $build_dir/flye_conda_env
    $flye_dir/flye -o $out_dir \
	-t $threads \
	-g $genome_size \
	--keep-haplotypes \
	--${long_reads_type} $long_reads \
	-i 2
    source $miniconda3_dir/deactivate
    perl $LRSDAY_HOME/scripts/simplify_seq_name.pl -i $out_dir/assembly.fasta -o $prefix.assembly.$assembler.fa
elif [[ "$assembler" == "hifiasm" ]]
then
    if [[ "$canu_triobinning_mode" == "yes" ]]
    then
        echo "ERROR: canu_triobinning_mode=\"yes\" is only supported when assembler=\"canu\"." >&2
        exit 1
    fi
    if [[ -z "${hifiasm_dir:-}" || ! -x "$hifiasm_dir/hifiasm" ]]
    then
        echo "ERROR: hifiasm executable not found at \"${hifiasm_dir:-}/hifiasm\". Please check ../../env.sh and build/hifiasm_conda_env." >&2
        exit 1
    fi
    if [[ ! -s "$long_reads" ]]
    then
        echo "ERROR: missing or empty long_reads file: ${long_reads}" >&2
        exit 1
    fi

    hifiasm_base_args=()
    if [[ "$long_reads_type" == "pacbio-hifi" ]]
    then
        hifiasm_base_args=(-f0)
    elif [[ "$long_reads_type" == "nanopore-hq" || "$long_reads_type" == "nanopore-corrected" ]]
    then
        hifiasm_base_args=(--ont -f0)
    elif [[ "$long_reads_type" == "nanopore-raw" ]]
    then
        echo "WARNING: long_reads_type=\"nanopore-raw\" mapped to hifiasm --ont -f0; hifiasm --ont is intended for high-accuracy R10/Q20+ ONT reads." >&2
        hifiasm_base_args=(--ont -f0)
    elif [[ "$long_reads_type" == "pacbio-raw" || "$long_reads_type" == "pacbio-corrected" ]]
    then
        echo "ERROR: hifiasm does not support long_reads_type=\"${long_reads_type}\"; use pacbio-hifi or nanopore-hq/nanopore-raw/nanopore-corrected (or switch assembler to flye/canu)." >&2
        exit 1
    else
        echo "ERROR: unsupported long_reads_type for hifiasm: \"${long_reads_type}\"" >&2
        exit 1
    fi

    if [[ "$ploidy" == "haploid" ]]
    then
        hifiasm_base_args+=(-l0)
    elif [[ "$ploidy" != "diploid" ]]
    then
        echo "ERROR: unsupported ploidy for hifiasm (expected \"haploid\" or \"diploid\"): \"${ploidy}\"" >&2
        exit 1
    fi

    if [[ "$hifiasm_auto_hom_cov_retry" != "yes" && "$hifiasm_auto_hom_cov_retry" != "no" ]]
    then
        echo "ERROR: hifiasm_auto_hom_cov_retry must be \"yes\" or \"no\" (got \"${hifiasm_auto_hom_cov_retry}\")." >&2
        exit 1
    fi

    hifiasm_extra_args=()
    if [[ -n "$customized_hifiasm_parameters" ]]
    then
        read -r -a hifiasm_extra_args <<< "$customized_hifiasm_parameters"
    fi

    has_explicit_hom_cov=0
    effective_hom_cov=""
    for ((i = 0; i < ${#hifiasm_extra_args[@]}; i++))
    do
        arg="${hifiasm_extra_args[$i]}"
        if [[ "$arg" == "--hom-cov" ]]
        then
            has_explicit_hom_cov=1
            if (( i + 1 < ${#hifiasm_extra_args[@]} ))
            then
                effective_hom_cov="${hifiasm_extra_args[$((i + 1))]}"
            fi
        elif [[ "$arg" == --hom-cov=* ]]
        then
            has_explicit_hom_cov=1
            effective_hom_cov="${arg#--hom-cov=}"
        fi
    done

    hifiasm_python="$miniconda3_dir/python3"
    if [[ ! -x "$hifiasm_python" ]]
    then
        hifiasm_python="python3"
    fi

    mkdir -p "$out_dir"
    hifiasm_prefix="$out_dir/$prefix.asm"
    run1_log="$out_dir/$prefix.hifiasm.run1.log"
    hifiasm_cmd=("$hifiasm_dir/hifiasm" -o "$hifiasm_prefix" -t "$threads" "${hifiasm_base_args[@]}" "${hifiasm_extra_args[@]}" "$long_reads")
    echo "CMD: ${hifiasm_cmd[*]}"
    "${hifiasm_cmd[@]}" 2>&1 | tee "$run1_log"

    parse_flags=(--log "$run1_log" --sample-id "$prefix" --ploidy "$ploidy" --retry-ratio "$hifiasm_hom_cov_retry_ratio" --shell)
    if [[ "$has_explicit_hom_cov" -eq 1 ]]
    then
        parse_flags+=(--explicit-hom-cov)
    fi
    eval "$("$hifiasm_python" "$LRSDAY_HOME/scripts/parse_hifiasm_log.py" "${parse_flags[@]}")"
    echo "hifiasm diagnostics (run1): peak_hom=${ha_peak_hom} peak_het=${ha_peak_het} purge_hom_cov=${ha_purge_hom_cov} purge_dup_cov=${ha_purge_dup_cov} dedup_base=${ha_dedup_base} warnings=${ha_warnings}"

    final_log="$run1_log"
    hom_cov_retried="no"

    if [[ "$ploidy" == "diploid" && "$hifiasm_auto_hom_cov_retry" == "yes" && "$ha_should_retry_hom_cov" == "yes" && "$ha_recommended_hom_cov" -gt 0 ]]
    then
        echo "WARNING: purge_dups hom_cov (${ha_purge_hom_cov}) collapsed below ${hifiasm_hom_cov_retry_ratio}x of k-mer peak_hom (${ha_peak_hom}); auto-retrying hifiasm with --hom-cov ${ha_recommended_hom_cov}"
        retry_prefix="$out_dir/$prefix.asm_retry"
        retry_log="$out_dir/$prefix.hifiasm.run2.log"
        retry_cmd=("$hifiasm_dir/hifiasm" -o "$retry_prefix" -t "$threads" "${hifiasm_base_args[@]}" "${hifiasm_extra_args[@]}" --hom-cov "$ha_recommended_hom_cov" "$long_reads")
        echo "CMD (retry): ${retry_cmd[*]}"
        "${retry_cmd[@]}" 2>&1 | tee "$retry_log"
        hifiasm_prefix="$retry_prefix"
        final_log="$retry_log"
        hom_cov_retried="yes"
        effective_hom_cov="$ha_recommended_hom_cov"
        eval "$("$hifiasm_python" "$LRSDAY_HOME/scripts/parse_hifiasm_log.py" --log "$retry_log" --sample-id "$prefix" --ploidy "$ploidy" --retry-ratio "$hifiasm_hom_cov_retry_ratio" --explicit-hom-cov --shell)"
        echo "hifiasm diagnostics (retry): peak_hom=${ha_peak_hom} peak_het=${ha_peak_het} purge_hom_cov=${ha_purge_hom_cov} purge_dup_cov=${ha_purge_dup_cov} dedup_base=${ha_dedup_base} warnings=${ha_warnings}"
    fi

    stats_flags=(
        --log "$final_log"
        --sample-id "$prefix"
        --ploidy "$ploidy"
        --retry-ratio "$hifiasm_hom_cov_retry_ratio"
        --retried "$hom_cov_retried"
        --effective-hom-cov "$effective_hom_cov"
        --out-tsv "$prefix.hifiasm_stats.tsv"
    )
    if [[ "$has_explicit_hom_cov" -eq 1 || "$hom_cov_retried" == "yes" ]]
    then
        stats_flags+=(--explicit-hom-cov)
    fi
    "$hifiasm_python" "$LRSDAY_HOME/scripts/parse_hifiasm_log.py" "${stats_flags[@]}"

    p_gfa="${hifiasm_prefix}.bp.p_ctg.gfa"
    [[ -s "$p_gfa" ]] || p_gfa="${hifiasm_prefix}.p_ctg.gfa"
    gfa_to_fasta "$p_gfa" "$prefix.primary.fa"

    rm -f "$prefix.hap1.fa" "$prefix.hap2.fa" "$prefix.hap1.stats.txt" "$prefix.hap2.stats.txt"
    if [[ "$ploidy" == "diploid" ]]
    then
        h1_gfa="${hifiasm_prefix}.bp.hap1.p_ctg.gfa"
        [[ -s "$h1_gfa" ]] || h1_gfa="${hifiasm_prefix}.hap1.p_ctg.gfa"
        h2_gfa="${hifiasm_prefix}.bp.hap2.p_ctg.gfa"
        [[ -s "$h2_gfa" ]] || h2_gfa="${hifiasm_prefix}.hap2.p_ctg.gfa"
        if [[ -s "$h1_gfa" && -s "$h2_gfa" ]]
        then
            gfa_to_fasta "$h1_gfa" "$prefix.hap1.fa"
            gfa_to_fasta "$h2_gfa" "$prefix.hap2.fa"
        else
            echo "WARNING: hifiasm did not produce non-empty hap1 and hap2 GFAs for diploid sample ${prefix} (sample may be homozygous or unlinked); keeping primary assembly only."
        fi
    fi
elif [[ "$assembler" == "wtdbg2" ]]
then
    mkdir $out_dir
    cd $out_dir
    $wtdbg2_dir/wtdbg2 -t $threads -L 5000 -i ./../$long_reads -fo $prefix
    $wtdbg2_dir/wtpoa-cns -t $threads -i $prefix.ctg.lay.gz -fo $prefix.ctg.lay.fa
    cd ..
    perl $LRSDAY_HOME/scripts/simplify_seq_name.pl -i $out_dir/$prefix.ctg.lay.fa -o $prefix.assembly.$assembler.fa
elif [[ "$assembler" == "smartdenovo" ]]
then
    mkdir $out_dir
    cd $out_dir
    # $smartdenovo_dir/smartdenovo.pl -p $prefix -t $threads -c 1 ./../$long_reads > $prefix.mak
    $smartdenovo_dir/smartdenovo_customized.pl -p $prefix -t $threads -c 1 ./../$long_reads > $prefix.mak
    make -f $prefix.mak
    cd ..
    perl $LRSDAY_HOME/scripts/simplify_seq_name.pl -i $out_dir/$prefix.dmo.cns  -o $prefix.assembly.$assembler.fa
elif [[ "$assembler" == "shasta" ]]
then
    if [[ "$long_reads_type" == "pacbio-hifi" ]] 
    then
        long_reads_type="HiFi-Oct2021"
    elif [[ "$long_reads_type" == "nanopore-raw" || "$long_reads_type" == "pacbio-raw" ]]
    then
        long_reads_type="Nanopore-Dec2019"
    elif [[ "$long_reads_type" == "nanopore-corrected" || "$long_reads_type" == "pacbio-corrected" || "$long_reads_type" == "nanopore-hq" ]]
    then
	long_reads_type="R10-Slow-Nov2022"
    fi
    perl $LRSDAY_HOME/scripts/fastq2fasta.pl -i $long_reads -o $prefix.long_reads.fa
    $shasta_dir/shasta --input $prefix.long_reads.fa --assemblyDirectory $out_dir --config $long_reads_type
    perl $LRSDAY_HOME/scripts/simplify_seq_name.pl -i $out_dir/Assembly.fasta -o $prefix.assembly.$assembler.fa
    rm $prefix.long_reads.fa
elif [[ "$assembler" == "canu-flye" ]]
then
    OLDIFS=$IFS;
    IFS=";"
    customized_canu_parameters_array=($customized_canu_parameters)
    IFS=$OLDIFS;
    printf "%s\n" "${customized_canu_parameters_array[@]}" > $prefix.customized_canu_parameters.spec
    $canu_dir/canu -correct -p $prefix -d $out_dir/canu \
	-s $prefix.customized_canu_parameters.spec \
	useGrid=false \
	maxThreads=$threads \
	genomeSize=$genome_size \
	gnuplot=$gnuplot_dir/gnuplot \
	-${long_reads_type} $long_reads
    mv $prefix.customized_canu_parameters.spec ./$out_dir/canu
    if [[ "$long_reads_type" == "pacbio-raw" || "$long_reads_type" == "pacbio-corrected" || "$long_reads_type" == "pacbio-hifi"  ]]
    then
	long_reads_type="pacbio-corr"
    elif [[ "$long_reads_type" == "nanopore-raw" || "$long_reads_type" == "nanopore-corrected" || "$long_reads_type" == "nanopore-hq" ]]
    then
        long_reads_type="nano-corr"
    fi
    source $miniconda3_dir/activate $build_dir/flye_conda_env
    $flye_dir/flye -o $out_dir/flye \
	-t $threads \
	-g $genome_size \
	--keep-haplotypes \
	--${long_reads_type} $out_dir/canu/$prefix.correctedReads.fasta.gz \
	-i 2
    source $miniconda3_dir/deactivate
    perl $LRSDAY_HOME/scripts/simplify_seq_name.pl -i $out_dir/flye/assembly.fasta -o $prefix.assembly.$assembler.fa
elif [[ "$assembler" == "canu-wtdbg2" ]]
then
    OLDIFS=$IFS;
    IFS=";"
    customized_canu_parameters_array=($customized_canu_parameters)
    IFS=$OLDIFS;
    printf "%s\n" "${customized_canu_parameters_array[@]}" > $prefix.customized_canu_parameters.spec
    $canu_dir/canu -correct -p $prefix -d $out_dir/canu \
	-s $prefix.customized_canu_parameters.spec \
        useGrid=false \
        maxThreads=$threads \
        genomeSize=$genome_size \
        gnuplot=$gnuplot_dir/gnuplot \
        -${long_reads_type} $long_reads 
    mv $prefix.customized_canu_parameters.spec ./$out_dir/canu
    mkdir -p $out_dir/wtdbg2
    cd $out_dir/wtdbg2
    $wtdbg2_dir/wtdbg2 -t $threads -L 5000 -i ./../canu/$prefix.correctedReads.fasta.gz -fo $prefix
    $wtdbg2_dir/wtpoa-cns -t $threads -i $prefix.ctg.lay.gz -fo $prefix.ctg.lay.fa
    cd ../..
    perl $LRSDAY_HOME/scripts/simplify_seq_name.pl -i $out_dir/wtdbg2/$prefix.ctg.lay.fa -o $prefix.assembly.$assembler.fa
elif [[ "$assembler" == "canu-smartdenovo" ]]
then
    OLDIFS=$IFS;
    IFS=";"
    customized_canu_parameters_array=($customized_canu_parameters)
    IFS=$OLDIFS;
    printf "%s\n" "${customized_canu_parameters_array[@]}" > $prefix.customized_canu_parameters.spec

    $canu_dir/canu -correct -p $prefix -d $out_dir/canu \
	-s $prefix.customized_canu_parameters.spec \
        useGrid=false \
        maxThreads=$threads \
        genomeSize=$genome_size \
        gnuplot=$gnuplot_dir/gnuplot \
        -${long_reads_type} $long_reads
    mv $prefix.customized_canu_parameters.spec ./$out_dir/canu
    mkdir -p $out_dir/smartdenovo
    cd $out_dir/smartdenovo
    $smartdenovo_dir/smartdenovo.pl -p $prefix -t $threads -c 1 ./../canu/$prefix.correctedReads.fasta.gz  > $prefix.mak
    make -f $prefix.mak
    cd ../..
    perl $LRSDAY_HOME/scripts/simplify_seq_name.pl -i $out_dir/smartdenovo/$prefix.dmo.cns  -o $prefix.assembly.$assembler.fa
elif [[ "$assembler" == "canu-shasta" ]]
then
    OLDIFS=$IFS;
    IFS=";"
    customized_canu_parameters_array=($customized_canu_parameters)
    IFS=$OLDIFS;
    printf "%s\n" "${customized_canu_parameters_array[@]}" > $prefix.customized_canu_parameters.spec

    $canu_dir/canu -correct -p $prefix -d $out_dir/canu \
	-s $prefix.customized_canu_parameters.spec \
        useGrid=false \
        maxThreads=$threads \
        genomeSize=$genome_size \
        gnuplot=$gnuplot_dir/gnuplot \
        -${long_reads_type} $long_reads 
    mv $prefix.customized_canu_parameters.spec ./$out_dir/canu
    if [[ "$long_reads_type" == "pacbio-hifi" ]]
    then
	long_reads_type="HiFi-Oct2021"
    else
	long_reads_type="R10-Slow-Nov2022"
    fi
    gunzip < $out_dir/canu/$prefix.correctedReads.fasta.gz > $out_dir/$prefix.correctedReads.fasta
    $shasta_dir/shasta --input $out_dir/$prefix.correctedReads.fasta --assemblyDirectory $out_dir/shasta --config $long_reads_type
    rm $out_dir/$prefix.correctedReads.fasta
    perl $LRSDAY_HOME/scripts/simplify_seq_name.pl -i $out_dir/shasta/Assembly.fasta -o $prefix.assembly.$assembler.fa
else
    echo "ERROR: unsupported assembler: \"${assembler}\"" >&2
    exit 1
fi

if [[ "$canu_triobinning_mode" == "no" ]]
then
    if [[ "$assembler" == "hifiasm" ]]
    then
        ln -sf "$prefix.primary.fa" "$prefix.assembly.raw.fa"
    else
        ln -sf "$prefix.assembly.$assembler.fa" "$prefix.assembly.raw.fa"
    fi
    # generate assembly statistics
    perl $LRSDAY_HOME/scripts/cal_assembly_stats.pl -i $prefix.assembly.raw.fa -o $prefix.assembly.raw.stats.txt
    if [[ "$assembler" == "hifiasm" && -s "$prefix.hap1.fa" && -s "$prefix.hap2.fa" ]]
    then
        perl $LRSDAY_HOME/scripts/cal_assembly_stats.pl -i $prefix.hap1.fa -o $prefix.hap1.stats.txt
        perl $LRSDAY_HOME/scripts/cal_assembly_stats.pl -i $prefix.hap2.fa -o $prefix.hap2.stats.txt
    fi

    # make the comparison between the assembled genome and the reference genome
    if [[ $vcf == "yes" || $dotplot == "yes" ]]
    then
        $mummer4_dir/nucmer -t $threads --maxmatch --nosimplify -p $prefix.assembly.raw  ref_genome.fa $prefix.assembly.raw.fa 
        $mummer4_dir/delta-filter -m $prefix.assembly.raw.delta > $prefix.assembly.raw.delta_filter
    fi
    
    # generate the vcf output
    if [[ $vcf == "yes" ]]
    then
	$mummer4_dir/show-coords -b -T -r -c -l -d  $prefix.assembly.raw.delta_filter > $prefix.assembly.raw.filter.coords
	$mummer4_dir/show-snps -C -T -l -r $prefix.assembly.raw.delta_filter > $prefix.assembly.raw.filter.snps
	perl $LRSDAY_HOME/scripts/mummer2vcf.pl -r ref_genome.fa -i $prefix.assembly.raw.filter.snps -t SNP -p $prefix.assembly.raw.filter
	perl $LRSDAY_HOME/scripts/mummer2vcf.pl -r ref_genome.fa -i $prefix.assembly.raw.filter.snps -t INDEL -p $prefix.assembly.raw.filter
	$samtools_dir/samtools faidx ref_genome.fa 
	awk '{printf("##contig=<ID=%s,length=%d>\n",$1,$2);}' ref_genome.fa.fai > $prefix.vcf_header.txt
	sed -i -e "/##reference/r $prefix.vcf_header.txt" $prefix.assembly.raw.filter.mummer2vcf.SNP.vcf
	sed -i -e "/##reference/r $prefix.vcf_header.txt" $prefix.assembly.raw.filter.mummer2vcf.INDEL.vcf
    fi
    
    # generate genome-wide dotplot
    if [[ $dotplot == "yes" ]]
    then
	$mummer4_dir/mummerplot --large --postscript $prefix.assembly.raw.delta_filter -p $prefix.assembly.raw.filter
	perl $LRSDAY_HOME/scripts/fine_tune_gnuplot.pl -i $prefix.assembly.raw.filter.gp -o $prefix.assembly.raw.filter_adjust.gp -r ref_genome.fa -q $prefix.assembly.raw.fa
	$gnuplot_dir/gnuplot < $prefix.assembly.raw.filter_adjust.gp
    fi
else
    
    ln -s $prefix.assembly.$assembler.fa $prefix.assembly.raw.fa
    ln -s $prefix.haplotype1.assembly.$assembler.fa $prefix.haplotype1.assembly.raw.fa
    ln -s $prefix.haplotype2.assembly.$assembler.fa $prefix.haplotype2.assembly.raw.fa
    # generate assembly statistics
    perl $LRSDAY_HOME/scripts/cal_assembly_stats.pl -i $prefix.assembly.raw.fa -o $prefix.assembly.raw.stats.txt
    perl $LRSDAY_HOME/scripts/cal_assembly_stats.pl -i $prefix.haplotype1.assembly.raw.fa -o $prefix.haplotype1.assembly.raw.stats.txt
    perl $LRSDAY_HOME/scripts/cal_assembly_stats.pl -i $prefix.haplotype2.assembly.raw.fa -o $prefix.haplotype2.assembly.raw.stats.txt
    
    # make the comparison between the assembled genome and the reference genome
    $mummer4_dir/nucmer -t $threads --maxmatch --nosimplify  -p $prefix.assembly.raw ref_genome.fa $prefix.assembly.raw.fa 
    $mummer4_dir/delta-filter -m  $prefix.assembly.raw.delta > $prefix.assembly.raw.delta_filter
    
    # generate the vcf output
    if [[ $vcf == "yes" ]]
    then
	$mummer4_dir/show-coords -b -T -r -c -l -d   $prefix.assembly.raw.delta_filter > $prefix.assembly.raw.filter.coords
	$mummer4_dir/show-snps -C -T -l -r $prefix.assembly.raw.delta_filter > $prefix.assembly.raw.filter.snps
	perl $LRSDAY_HOME/scripts/mummer2vcf.pl -r ref_genome.fa -i $prefix.assembly.raw.filter.snps -t SNP -p $prefix.assembly.raw.filter
	perl $LRSDAY_HOME/scripts/mummer2vcf.pl -r ref_genome.fa -i $prefix.assembly.raw.filter.snps -t INDEL -p $prefix.assembly.raw.filter
	$samtools_dir/samtools faidx ref_genome.fa 
	awk '{printf("##contig=<ID=%s,length=%d>\n",$1,$2);}' ref_genome.fa.fai > $prefix.vcf_header.txt
	sed -i -e "/##reference/r $prefix.vcf_header.txt" $prefix.assembly.raw.filter.mummer2vcf.SNP.vcf
	sed -i -e "/##reference/r $prefix.vcf_header.txt" $prefix.assembly.raw.filter.mummer2vcf.INDEL.vcf
    fi
    
    # generate genome-wide dotplot
    if [[ $dotplot == "yes" ]]
    then
	$mummer4_dir/mummerplot --large --postscript $prefix.assembly.raw.delta_filter -p $prefix.assembly.raw.filter
	perl $LRSDAY_HOME/scripts/fine_tune_gnuplot.pl -i $prefix.assembly.raw.filter.gp -o $prefix.assembly.raw.filter_adjust.gp -r ref_genome.fa -q $prefix.assembly.raw.fa
	$gnuplot_dir/gnuplot < $prefix.assembly.raw.filter_adjust.gp
    fi
fi

# clean up intermediate files
if [[ $debug == "no" ]]
then
    if [[ $vcf == "yes" || $dotplot == "yes" ]]
    then
        rm -f *.delta
        rm -f *.delta_filter
    fi
    if [[ "$assembler" == "hifiasm" ]]
    then
        rm -f "$out_dir"/*.bin
    fi

    if [[ "$canu_triobinning_mode" == "yes" ]]
    then
	rm parent1.ref_genome.fa
        rm parent2.ref_genome.fa
    fi

    if [[ $vcf == "yes" ]] 
    then
	rm *.filter.coords
	rm $prefix.vcf_header.txt
	rm $prefix.assembly.raw.filter.snps
    fi
    if [[ $dotplot == "yes" ]]
    then
	rm *.filter.fplot
        rm *.filter.rplot
	rm *.filter.gp
        rm *.filter_adjust.gp
        rm *.filter.ps
    fi
fi

############################
# checking bash exit status
if [[ $? -eq 0 ]]
then
    echo "#########################################################"
    echo ""
    echo "LRSDAY message: This bash script has been successfully processed! :)"
    echo ""
    echo "#########################################################"
    echo ""
    exit 0
fi
############################


