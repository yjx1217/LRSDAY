#!/bin/bash
set -e -o pipefail
#######################################
# load environment variables for LRSDAY
source ./../../env.sh

#######################################
# set project-specific variables
prefix="CPG_1a" # The file name prefix (only allowing strings of alphabetical letters, numbers, and underscores) for the processing sample. Default = "CPG_1a" for the testing example.          

threads=8 # The number of threads to use. Default = "8".

input_nuclear_genome_gff="./../09.Nuclear_Gene_Annotation/$prefix.nuclear_genome.gff3" # The file path of the input nuclear gene gff3 file generated in the task 09.Nuclear_Gene_Annotation. Set this variable as well as the following two variables to "" if you want to skip this step for the nuclear gene annotation. 
query_nuclear_genome_PoFF_faa="./../09.Nuclear_Gene_Annotation/$prefix.nuclear_genome.PoFF.faa" # The file path of the PoFF.faa file generated in the task 09.Nuclear_Gene_Annotation.Po
query_nuclear_genome_PoFF_gff="./../09.Nuclear_Gene_Annotation/$prefix.nuclear_genome.PoFF.gff" # The file path of the PoFF.gff file generated in the task 09.Nuclear_Gene_Annotation.

input_mitochondrial_genome_gff="./../10.Mitochondrial_Gene_Annotation/$prefix.mitochondrial_genome.gff3" # The file path of the input mitochondrial gene gff3 file generated in the task 10.Mitochondrial_Gene_Annotation. Set this variable as well as the following two variables to "" if you want to skip this step for the mitochondrial gene annotation. 
query_mitochondrial_genome_PoFF_faa="./../10.Mitochondrial_Gene_Annotation/$prefix.mitochondrial_genome.PoFF.faa" # The file path of the PoFF.faa file generated in the task 10.Mitochondrial_Gene_Annotation.
query_mitochondrial_genome_PoFF_gff="./../10.Mitochondrial_Gene_Annotation/$prefix.mitochondrial_genome.PoFF.gff" # The file path of the PoFF.gff file generated in the task 10.Mitochondrial_Gene_Annotation.

ref_PoFF_faa="$LRSDAY_HOME/data/SGDref.PoFF.faa" # The file path of the reference proteome file in FASTA format: for S. cerevisiae and its close relatives, you can directly use the pre-shipped file: SGDref.PoFF.faa; if you work with other organisms, you can check ProteinOrtho's manual for details on how to prepare such file.
ref_PoFF_gff="$LRSDAY_HOME/data/SGDref.PoFF.gff" # The path of the reference gene GFF file in GFF format: for S. cerevisiae and its close relatives, you can directly use the pre-shipped file: SGDref.PoFF.gff; if you work with other organisms, you can check ProteinOrtho's manual for details on how to prepare such file.

debug="no" # Whether to keep intermediate files for debugging. Use "yes" if prefer to keep intermediate files, otherwise use "no". Default = "no".
proteinortho_search="${PROTEINORTHO_SEARCH:-diamond}" # Similarity-search backend. Use "diamond" for speed or "blastp" to reproduce the legacy search backend. Default = "diamond".

ref_PoFF_faa_copy="$prefix.lrsday.ref.PoFF.faa"
ref_PoFF_gff_copy="$prefix.lrsday.ref.PoFF.gff"
query_nuclear_PoFF_faa_copy="$prefix.lrsday.query.nuclear_genome.PoFF.faa"
query_nuclear_PoFF_gff_copy="$prefix.lrsday.query.nuclear_genome.PoFF.gff"
query_mitochondrial_PoFF_faa_copy="$prefix.lrsday.query.mitochondrial_genome.PoFF.faa"
query_mitochondrial_PoFF_gff_copy="$prefix.lrsday.query.mitochondrial_genome.PoFF.gff"

cleanup_orthology_inputs () {
    rm -f -- \
        "$ref_PoFF_faa_copy" \
        "$ref_PoFF_gff_copy" \
        "$query_nuclear_PoFF_faa_copy" \
        "$query_nuclear_PoFF_gff_copy" \
        "$query_mitochondrial_PoFF_faa_copy" \
        "$query_mitochondrial_PoFF_gff_copy" \
        "proteinortho_cache_${prefix}.log"
}
trap cleanup_orthology_inputs EXIT

#######################################
# process the pipeline

test_file_existence () {
    local filename=$1

    if [[ ! -f $filename ]]
    then
        echo "The file $filename does not exists! Process terminated!"
        exit 1
    fi
}

test_file_existence "$ref_PoFF_faa"
test_file_existence "$ref_PoFF_gff"

case $proteinortho_search in
    diamond)
        proteinortho_binpath=$diamond_dir
        ;;
    blastp)
        proteinortho_binpath=$blast_dir
        ;;
    *)
        echo "Unsupported ProteinOrtho search backend: $proteinortho_search (expected diamond or blastp)"
        exit 1
        ;;
esac

test_file_existence "$proteinortho_dir/proteinortho"
test_file_existence "$proteinortho_binpath/$proteinortho_search"

proteinortho_graph_option=()
if [[ $debug == "no" ]]
then
    proteinortho_graph_option=(-nograph)
fi

run_proteinortho () {
    local project=$1
    local query_faa=$2

    echo "Running ProteinOrtho with $proteinortho_search for $project"
    "$proteinortho_dir/proteinortho" \
        -cpus="$threads" \
        -p="$proteinortho_search" \
        -binpath="$proteinortho_binpath" \
        -force \
        -singles \
        -synteny \
        "${proteinortho_graph_option[@]}" \
        -project="$project" \
        "$query_faa" \
        "$ref_PoFF_faa_copy"
}

cleanup_proteinortho_graphs () {
    local project=$1

    rm -f -- \
        "$project.ffadj-graph" \
        "$project.blast-graph" \
        "$project.proteinortho-graph" \
        "$project.poff-graph"
}

cp -- "$ref_PoFF_faa" "$ref_PoFF_faa_copy"
cp -- "$ref_PoFF_gff" "$ref_PoFF_gff_copy"

# process nuclear gene annotation
if [[ -n $input_nuclear_genome_gff ]]
then 
    echo "The variable input_nuclear_genome_gff has been specified, so expecting input files specified for query_nuclear_genome_PoFF_faa and query_nuclear_genome_PoFF_gff"
    test_file_existence "$query_nuclear_genome_PoFF_faa"
    test_file_existence "$query_nuclear_genome_PoFF_gff"
    cp -- "$query_nuclear_genome_PoFF_faa" "$query_nuclear_PoFF_faa_copy"
    cp -- "$query_nuclear_genome_PoFF_gff" "$query_nuclear_PoFF_gff_copy"
    run_proteinortho "$prefix.nuclear_genome" "$query_nuclear_PoFF_faa_copy"
    perl "$LRSDAY_HOME/scripts/update_gff3_by_proteinortho.pl" -i "$input_nuclear_genome_gff" -x "$prefix.nuclear_genome.proteinortho.tsv" -r "$ref_PoFF_faa_copy" -q "$query_nuclear_PoFF_faa_copy" -o "$prefix.nuclear_genome.SGD_orthology_mapped.gff3"


    if [[ $debug == "no" ]]
    then
        cleanup_proteinortho_graphs "$prefix.nuclear_genome"
    fi
fi

# process mitochondrial gene annotation
if [[ -n $input_mitochondrial_genome_gff ]]
then 
    echo "The variable input_mitochondrial_genome_gff has been specified, so expecting input files specified for query_mitochondrial_genome_PoFF_faa and query_mitochondrial_genome_PoFF_gff"
    test_file_existence "$query_mitochondrial_genome_PoFF_faa"
    test_file_existence "$query_mitochondrial_genome_PoFF_gff"
    cp -- "$query_mitochondrial_genome_PoFF_faa" "$query_mitochondrial_PoFF_faa_copy"
    cp -- "$query_mitochondrial_genome_PoFF_gff" "$query_mitochondrial_PoFF_gff_copy"
    run_proteinortho "$prefix.mitochondrial_genome" "$query_mitochondrial_PoFF_faa_copy"
    perl "$LRSDAY_HOME/scripts/update_gff3_by_proteinortho.pl" -i "$input_mitochondrial_genome_gff" -x "$prefix.mitochondrial_genome.proteinortho.tsv" -r "$ref_PoFF_faa_copy" -q "$query_mitochondrial_PoFF_faa_copy" -o "$prefix.mitochondrial_genome.SGD_orthology_mapped.gff3"

    if [[ $debug == "no" ]]
    then
        cleanup_proteinortho_graphs "$prefix.mitochondrial_genome"
    fi
fi


# clean up intermediate files
if [[ $debug == "no" ]]
then
    cleanup_orthology_inputs
fi
trap - EXIT
    
############################
# checking bash exit status
if [[ $? -eq 0 ]]
then
    echo ""
    echo "LRSDAY message: This bash script has been successfully processed! :)"
    echo ""
    echo ""
    exit 0
fi
############################
