#!/bin/bash

# Script      : CNV_analysis_multi_bin_parallel.sh
# Description : Perform Copy Number Variation (CNV) analysis in parallel for multiple bin sizes using SavvyCNV and ClassifyCNV tools.
#               It generates coverage binner files, identifies CNVs, annotates them, and filters the results.
# Usage       : bash CNV_analysis_multi_bin_parallel.sh <input_bam_file> <gender> <output_directory>
# Author      : Muhammad Ashraf
# Date        : 22 October 2025

set -euo pipefail

# === Input arguments ===
file=$1    # <SampleName>.bam
gender=$2  # either MALE or FEMALE
outdir=$3  # <SampleName>/cnv/<SampleName>

sample_file=$(basename "${file}")
sample=${sample_file%%.*}

# === Tool paths ===
SCRIPTS="$(dirname "$(readlink -f "$0")")"
PIPELINE_DIR="$(dirname $SCRIPTS)"
GATK_LOCAL_JAR="${PIPELINE_DIR}/tools/gatk-4.6.1.0/gatk-package-4.6.1.0-local.jar"
SavvySuite="${PIPELINE_DIR}/tools/SavvySuite"
ClassifyCNV="${PIPELINE_DIR}/tools/ClassifyCNV"
cytobands_file="${SavvySuite}/cytobands/cytoBand.txt"
controls_dir="${SavvySuite}/Controls/new_cohort/${gender}"

# Add Java tools to CLASSPATH
export CLASSPATH=${GATK_LOCAL_JAR}:${SavvySuite}

# === Bin sizes to run in parallel ===
bin_sizes=(200 2000 20000 200000 2000000)

# === Prepare directories ===
mkdir -p ${outdir}
rm -rf ${ClassifyCNV}/$sample*

echo "=== Starting parallel CNV analysis for ${sample} ==="
echo "Input BAM: ${file}"
echo "Gender: ${gender}"
echo "Output dir: ${outdir}"
echo "Bin sizes: ${bin_sizes[@]}"
echo "=========================================="

# === Define function for one bin size ===
run_cnv_analysis() {
    local bin_size=$1
    local sample=$2
    local file=$3
    local outdir=$4
    local cytobands_file=$5
    local controls_dir=$6
    local ClassifyCNV=$7

    bin_outdir="${outdir}/bin_${bin_size}"
    mkdir -p "${bin_outdir}"

    [[ -f "${bin_outdir}/${sample}.cnv_plot.pdf" ]] && return 0

    log_file="${bin_outdir}/run_${bin_size}.log"
    exec > "${log_file}" 2>&1

    echo ">>> [${sample}] Starting bin size ${bin_size} analysis..."

    # Step 1: Coverage Binner
    java -Xmx2g CoverageBinner -d "${bin_size}" "${file}" > "${bin_outdir}/${sample}.${bin_size}.coverageBinner"

    # Step 2: Select Suitable Controls
    python3 ${SCRIPTS}/select_savvycnv_controls.py --case "${bin_outdir}/${sample}.${bin_size}.coverageBinner" \
            --controls ${controls_dir}/*.${bin_size}.* -d ${bin_size} -o ${bin_outdir} --sv 0

    # Step 3: SavvyCNV
    java -Xmx200g SavvyCNV \
        -d "${bin_size}" -trans 0.0000000001 -sv 0 \
        -a -cytoBands "${cytobands_file}" \
        -case "${bin_outdir}/${sample}.${bin_size}.coverageBinner" \
        -control $(cat ${bin_outdir}/${sample}.${bin_size}.selected_controls.txt) \
        -data -headers > "${bin_outdir}/${sample}.${bin_size}.CNVs.raw.tsv" 2> "${bin_outdir}/${sample}.${bin_size}.CNVs.raw.log"

    if tail -n1 "${bin_outdir}/${sample}.${bin_size}.CNVs.raw.log" | awk -F'\t' 'BEGIN { exit !($2 > 0.2) }'; then
        touch "${bin_outdir}/${sample}.${bin_size}.CNVs.tsv"; 
    fi

    # # Step 3: Filter CNVs (depth > 10 and (quality_per_size > 10 or (quality_per_size > 5 and relative_dosage > 0.1)))
    # awk 'BEGIN {FS=OFS="\t"} (NR == 1 || ($5 > 10 && (($8 > 10) || ($8 > 5 && $9 > 0.1))))' \
    #     "${bin_outdir}/${sample}.${bin_size}.CNVs.raw.tsv" > "${bin_outdir}/${sample}.${bin_size}.CNVs.filtered.tsv"

    # Step 3: Filter CNVs ()
    awk -f ${SCRIPTS}/savvycnv_qc.awk "${bin_outdir}/${sample}.${bin_size}.CNVs.raw.tsv" > "${bin_outdir}/${sample}.${bin_size}.CNVs.filtered.tsv"

    # Step 4: Annotate CNVs using ClassifyCNV
    mkdir -p "${ClassifyCNV}/temp_${bin_size}/"
    rm -rf ${ClassifyCNV}/temp_${bin_size}/*
    cat "${bin_outdir}/${sample}.${bin_size}.CNVs.filtered.tsv" | cut -f1-4 | sed 's/Deletion/DEL/g' | sed 's/Duplication/DUP/g' | tail -n +2 > "${ClassifyCNV}/${sample}_${bin_size}.bed"
    python3 "${ClassifyCNV}/ClassifyCNV.py" --infile "${ClassifyCNV}/${sample}_${bin_size}.bed" --GenomeBuild hg38 --outdir "${ClassifyCNV}/temp_${bin_size}/" > /dev/null
    cut -f2-7,43,44 "${ClassifyCNV}/temp_${bin_size}/Scoresheet.txt" > "${bin_outdir}/${sample}.${bin_size}.CNVs.annotated.tsv"

    # # Step 5: Filter annotated CNVs to exclude benign and intergenic CNVs
    # awk 'BEGIN {FS=OFS="\t"} (tolower($5) !~ /benign/ && $8 != "")' \
    #     "${bin_outdir}/${sample}.${bin_size}.CNVs.annotated.tsv" > "${bin_outdir}/${sample}.${bin_size}.CNVs.annotated.filtered.tsv"

    # Step 6: Join annotated CNVs with filtered CNVs
    python3 ${PIPELINE_DIR}/scripts/join_cnvs.py \
        "${bin_outdir}/${sample}.${bin_size}.CNVs.annotated.tsv" \
        "${bin_outdir}/${sample}.${bin_size}.CNVs.filtered.tsv" \
        "${bin_outdir}/${sample}.${bin_size}.CNVs.tsv"

    # Step 7: Clean up intermediate files
    mv "${bin_outdir}/${sample}.${bin_size}.coverageBinner.${bin_size}.cnvs.pdf" "${bin_outdir}/${sample}.cnv_plot.pdf"
    rm -f ${bin_outdir}/*tempFile0*
    rm -f "${ClassifyCNV}/${sample}_${bin_size}.bed"
    rm -rf ${ClassifyCNV}/temp_${bin_size}
    echo ">>> [${sample}] Completed bin size ${bin_size} — results in ${bin_outdir}/"
}

export -f run_cnv_analysis

# === Run all bin sizes in parallel ===
for bin_size in "${bin_sizes[@]}"; do
    run_cnv_analysis "${bin_size}" "${sample}" "${file}" "${outdir}" "${cytobands_file}" "${controls_dir}" "${ClassifyCNV}" &
done

# === Wait for all background jobs ===
wait

# Aggregate all bins to one file
head -n 1 ${outdir}/bin_${bin_sizes[0]}/${sample}.${bin_sizes[0]}.CNVs.tsv > ${outdir}/${sample}_all_bins.tsv

for bin_size in "${bin_sizes[@]}"; do
    tail -n +2 ${outdir}/bin_${bin_size}/${sample}.${bin_size}.CNVs.tsv 
done | awk -F'\t' -v OFS='\t' '{ last[$20] = $0 } END { for (i in last) print last[i] }' >> ${outdir}/${sample}_all_bins.tsv

( echo -e "Gene\tCount"; cut -f19 ${outdir}/${sample}_all_bins.tsv | sed 's/, /\n/g' | sort | uniq -c | \
sed -E 's/^\s+//g' | sort -nr | awk -F' ' 'BEGIN {OFS="\t"} {print $2, $1}' ) > ${outdir}/${sample}_cnv_counts.tsv

# Annotate with GeneBe and Franklin APIs
python3 ${SCRIPTS}/annotate_cnvs.py --input ${outdir}/${sample}_all_bins.tsv --output ${outdir}/${sample}_all_bins_annotated.tsv

awk -F'\t' 'NR==1 || (tolower($6)~/benign/) + (tolower($21)~/benign/) + (tolower($26)~/benign/) < 2 &&
  $23==$23+0 && $23>=0 && $30==$30+0 && $30>=0 && $9!="" &&
  $22!="" && $29!="" && tolower($22) !~ /hla/ && tolower($29) !~ /hla/' ${outdir}/${sample}_all_bins_annotated.tsv > ${outdir}/${sample}_CNVs.tsv

# Perform the HTML rendering
python3 ${SCRIPTS}/html_render.py ${outdir}/${sample}_CNVs.tsv ${PIPELINE_DIR}/scripts/cnv_template.html

echo "=========================================="
echo "All CNV analyses completed successfully for all bin sizes!"
echo "Results saved under ${outdir}/"


# CNVs classifications
# ACMG: at least 2 of 3 columns (6,21,26) contain the word benign (case inseneitive)
# Scores: both columns 23 and 30 are >= 0
# Genes: both columns 22 and 29 neither are empty nor contain HLA
# OMIM: column 9 is not empty