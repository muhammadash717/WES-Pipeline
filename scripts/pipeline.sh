#!/bin/bash

# Updates/Improvments:
#    - Filter out INDELS larger than 50 bp.

# Locate Java 21 executable.
find_java_21() {
  for j in \
    "${JAVA_HOME:-}/bin/java" \
    /usr/lib/jvm/java-21*/bin/java \
    /usr/lib/jvm/jdk-21*/bin/java \
    /opt/java/openjdk-21*/bin/java \
    "$(command -v java)"
  do
    [[ -x "$j" ]] || continue
    
    if "$j" -version 2>&1 | grep -q 'version "21'; then
      echo "$j"
      return 0
    fi
  done
  return 1
}

# Function to print elapsed time
print_elapsed_time() {
    local start="$1"
    local end elapsed hours minutes seconds
    end=$(date +%s)
    elapsed=$((end - start))
    hours=$((elapsed / 3600))
    minutes=$(((elapsed % 3600) / 60))
    seconds=$((elapsed % 60))
    printf "\t(%01d hrs %01d mins %01d secs)\n" "$hours" "$minutes" "$seconds"
}

# Record the start time of the pipeline
START=$(date +%s)

# Exit on error, undefined variable, or error in a pipeline
set -euo pipefail

# Input FASTQ files
R1=$1
[[ -f $R1 ]] || { echo "ERROR: R1 file not found!"; exit 1; }

R2="${R1//_R1_/_R2_}"
[[ "$R2" == "$R1" || ! -f "$R2" ]] && R2="${R1//_1/_2}"
[[ "$R2" == "$R1" || ! -f "$R2" ]] && { echo "ERROR: R2 file not found!"; exit 1; }

# Sample name extraction
SAMPLE_NAME="$(basename "${R1}" | cut -d'_' -f1)"

# Directories
SCRIPTS="$(dirname "$(readlink -f "$0")")"
PIPELINE_DIR="$(dirname $SCRIPTS)"
RESULTS_DIR="${PIPELINE_DIR}/results"
OUTPUT_DIR="${RESULTS_DIR}/${SAMPLE_NAME}"
TMP_DIR="${OUTPUT_DIR}/tmp"
FLAG_DIR="${OUTPUT_DIR}/flags"

# Exit if there is less than 2TB of free space
free_space=$(df -BT --output=avail ${RESULTS_DIR} | tail -1 | tr -dc '[0-9]')
if [[ "$free_space" -lt 2 ]]; then echo "ERROR: There is less than 2TB of free space. Exiting..." && exit 1; fi

# Exit if ${OUTPUT_DIR}/analysis_complete.txt exists, indicating a completed analysis (one line command)
[[ -f "${OUTPUT_DIR}/analysis_complete.txt" ]] && { echo "ERROR: Analysis for ${SAMPLE_NAME} already completed!"; exit 1; }

# Output folders
mkdir -p ${OUTPUT_DIR}/{bam,vcf,annotation,logs,qc_metrics,cnv,flags,expansions,final}
mkdir -p ${TMP_DIR}
mkdir -p ${FLAG_DIR}

rm -rf ${TMP_DIR}/*        # Remove any existing temporary files to ensure a clean start

# Activate the virtual environment (if present)
[[ -f "${PIPELINE_DIR}/venv/bin/activate" ]] && source "${PIPELINE_DIR}/venv/bin/activate"

# Logging setup
exec > >(tee ${OUTPUT_DIR}/${SAMPLE_NAME}.stdout.log)
exec 2> >(tee ${OUTPUT_DIR}/${SAMPLE_NAME}.stderr.log >&2)

# Reference genome and tools paths
REF="${PIPELINE_DIR}/tools/GRCh38/GCA_000001405.15_GRCh38_no_alt_analysis_set.fna"
[[ -f $REF ]] || { echo "ERROR: Reference genome file not found!" >&2; exit 1; }

# Resolve Java binary and fail fast if Java 21 is unavailable
JAVA_BIN=$(find_java_21) || { echo "ERROR: Java 21 not found or not executable: $JAVA_BIN" >&2; exit 1; }
JAVA_OPTIONS="-Dsamjdk.use_async_io_read_samtools=true -Dsamjdk.use_async_io_write_samtools=true -Dsamjdk.use_async_io_write_tribble=false -Dsamjdk.compression_level=2"

GATK_LOCAL_JAR="${PIPELINE_DIR}/tools/gatk-4.6.1.0/gatk-package-4.6.1.0-local.jar"
[[ -f $GATK_LOCAL_JAR ]] || { echo "ERROR: GATK jar not found: $GATK_LOCAL_JAR" >&2; exit 1; }

SAMTOOLS="${PIPELINE_DIR}/tools/samtools-1.22.1/samtools"
[[ -f $SAMTOOLS ]] || { echo "ERROR: SAMtools executable not found!" >&2; exit 1; }

BCFTOOLS="${PIPELINE_DIR}/tools/bcftools-1.22/bcftools"
[[ -f $BCFTOOLS ]] || { echo "ERROR: BCFtools executable not found!" >&2; exit 1; }

TABIX="${PIPELINE_DIR}/tools/htslib-1.22.1/tabix"
[[ -f $TABIX ]] || { echo "ERROR: Tabix executable not found!" >&2; exit 1; }

FASTQC="${PIPELINE_DIR}/tools/FastQC/fastqc"
[[ -f $FASTQC ]] || { echo "ERROR: FastQC executable not found!" >&2; exit 1; }

BWA_MEM2="${PIPELINE_DIR}/tools/bwa-mem2-2.2.1_x64-linux/bwa-mem2"
[[ -f $BWA_MEM2 ]] || { echo "ERROR: BWA-MEM2 executable not found!" >&2; exit 1; }

EXPANSION_HUNTER="${PIPELINE_DIR}/tools/ExpansionHunter-v5.0.0-linux_x86_64/bin/ExpansionHunter"
[[ -f $EXPANSION_HUNTER ]] || { echo "ERROR: ExpansionHunter executable not found!" >&2; exit 1; }

EXPANSION_CATALOG="${PIPELINE_DIR}/tools/ExpansionHunter-v5.0.0-linux_x86_64/variant_catalog/hg38/variant_catalog.json"
[[ -f $EXPANSION_CATALOG ]] || { echo "ERROR: Expansion Catalog file not found!" >&2; exit 1; }

# INTERVALS="${PIPELINE_DIR}/tools/twist_exome_bed_files/hg38_exome_v2.0.2_flanking_100bp"          # Splitted by chromosome (*_chr10.bed)
# INTERVALS_20bp="${PIPELINE_DIR}/tools/twist_exome_bed_files/hg38_exome_v2.0.2_flanking_20bp.bed"  # For the SNVs
INTERVALS="${PIPELINE_DIR}/tools/bgi_bed_files/BGI_Exome_V5_kit_flanking_100bp"
INTERVALS_20bp="${PIPELINE_DIR}/tools/bgi_bed_files/BGI_Exome_V5_kit_flanking_20bp.bed"
[[ -f $INTERVALS_20bp ]] || { echo "ERROR: 20bp Intervals BED file not found!" >&2; exit 1; }
[[ -f "${INTERVALS}_chr10.bed" ]] || { echo "ERROR: Splitted Intervals are not found!" >&2; exit 1; }

KNOWN_SITES_1="${PIPELINE_DIR}/tools/known_sites/Homo_sapiens_assembly38.known_sites"
KNOWN_SITES_2="${PIPELINE_DIR}/tools/known_sites/Homo_sapiens_assembly38.known_indels"

[[ -f ${KNOWN_SITES_1}.chr10.vcf.gz ]] || { echo "ERROR: Known Sites files are not found!" >&2; exit 1; }
[[ -f ${KNOWN_SITES_2}.chr10.vcf.gz ]] || { echo "ERROR: Known INDELs files are not found!" >&2; exit 1; }


CHROMOSOMES=(1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16 17 18 19 20 21 22 X Y M)
CHRS=$((${#CHROMOSOMES[@]} - 2)) # exclude small chromosomes (M and Y)

TOTAL_THREADS=$(nproc)
THREADS=$((TOTAL_THREADS-1)) # Leave 1 thread as buffer
BWA_THREADS=$((THREADS * 4 / 5)) # Using 80%        (Used also for QC)
# SORT_THREADS=$((THREADS * 3 / 10)) # Using 30%
THREADS_PER_CHR=$(((THREADS / CHRS) + 1))

TOTAL_MEMORY=$(free -g | awk '/^Mem:/ {print $7}')
MEMORY=$((TOTAL_MEMORY))
MEMORY_PER_CHR=$(((MEMORY / CHRS) - 1))
MEMORY_PER_THREAD=$(((MEMORY / THREADS) - 1))

python3 ${SCRIPTS}/WES_fancy.py ${SAMPLE_NAME}

echo "***** R1: ${R1} *****"
echo "***** R2: ${R2} *****"

echo "***** Results Directory: ${OUTPUT_DIR} *****"

if [[ -f "${PIPELINE_DIR}/HPO/${SAMPLE_NAME}_hpo.txt" ]]; then
    HPO="${PIPELINE_DIR}/HPO/${SAMPLE_NAME}_hpo.txt"
    echo "***** Sample Phenotype found. Using HPO terms given. *****"
else
    HPO=""
    echo "***** WARNING: No Phenotypes file found. Proceeding blindly *****"
fi

echo -n "***** Utilizing ${THREADS}/${TOTAL_THREADS} CPUs (${THREADS_PER_CHR}/chr)"
echo " and ${MEMORY}/${TOTAL_MEMORY} GB RAM (${MEMORY_PER_CHR}GB/chr and ${MEMORY_PER_THREAD}GB/thread) *****"
echo "***** Using BED Intervals: $(basename ${INTERVALS%_*_*}) *****"
echo

### Step 0: Quality Control with FastQC... ###
(
    if [ ! -f "${FLAG_DIR}/${SAMPLE_NAME}_FastQC.DONE" ]; then
        (${FASTQC} ${R1} --outdir=${OUTPUT_DIR}/qc_metrics; ${FASTQC} ${R2} --outdir=${OUTPUT_DIR}/qc_metrics) &> ${OUTPUT_DIR}/logs/00_FastQC.log
        [ $? -eq 0 ] && touch "${FLAG_DIR}/${SAMPLE_NAME}_FastQC.DONE" || touch "${FLAG_DIR}/${SAMPLE_NAME}_FastQC.FAIL"
    fi
) &

# ### Step 1: Alignment... ###
# ALIGNMENT_START=$(date +%s); echo -ne "[`date`]\tStep 1: Alignment... "
# (
#     if [[ ! -f "${FLAG_DIR}/${SAMPLE_NAME}_Alignment.DONE" ]]; then
#         if ${BWA_MEM2} mem -t ${BWA_THREADS} -R "@RG\tID:${SAMPLE_NAME}\tSM:${SAMPLE_NAME}\tPL:MGI" ${REF} ${R1} ${R2} | \
#             ${SAMTOOLS} sort -@ ${SORT_THREADS} -m ${MEMORY_PER_THREAD}G -l 1 --write-index -O BAM -T ${TMP_DIR} -o "${OUTPUT_DIR}/bam/${SAMPLE_NAME}.sorted.bam" -; then
#             touch "${FLAG_DIR}/${SAMPLE_NAME}_Alignment.DONE" && rm -f "${FLAG_DIR}/${SAMPLE_NAME}_Alignment.FAIL"
#         else
#             touch "${FLAG_DIR}/${SAMPLE_NAME}_Alignment.FAIL"
#             exit 1
#         fi
#     fi
# ) &> ${OUTPUT_DIR}/logs/01_Alignment.log
# print_elapsed_time "$ALIGNMENT_START"

### Step 1: Alignment... ###
ALIGNMENT_START=$(date +%s); echo -ne "[`date`]\tStep 1: Alignment... "
(
    if [[ ! -f "${FLAG_DIR}/${SAMPLE_NAME}_Alignment.DONE" ]]; then
        if bash ${SCRIPTS}/01_Alignment.sh ${R1} ${R2} ${REF} "${OUTPUT_DIR}/bam/${SAMPLE_NAME}.qgrouped.bam"; then
            touch "${FLAG_DIR}/${SAMPLE_NAME}_Alignment.DONE" && rm -f "${FLAG_DIR}/${SAMPLE_NAME}_Alignment.FAIL"
        else
            touch "${FLAG_DIR}/${SAMPLE_NAME}_Alignment.FAIL"
            exit 1
        fi
    fi
) &> ${OUTPUT_DIR}/logs/01_Alignment.log
print_elapsed_time "$ALIGNMENT_START"

# ### Step 2a: Mark Duplicates... ###
# DEDUP_START=$(date +%s); echo -ne "[`date`]\tStep 2a: Marking Duplicate Reads... "
# (
#     if [[ ! -f "${FLAG_DIR}/${SAMPLE_NAME}_MarkDuplicates.DONE" ]]; then
#         if ${JAVA_BIN} -Xmx${MEMORY}G ${JAVA_OPTIONS} -jar ${GATK_LOCAL_JAR} MarkDuplicatesSpark \
#             --input ${OUTPUT_DIR}/bam/${SAMPLE_NAME}.sorted.bam \
#             --output ${OUTPUT_DIR}/bam/${SAMPLE_NAME}.dedup.bam \
#             --tmp-dir ${TMP_DIR} \
#             --metrics-file ${OUTPUT_DIR}/qc_metrics/${SAMPLE_NAME}.dedup.metrics.txt \
#             --conf spark.local.dir="$TMP_DIR" \
#             --spark-master local[${SPARK_THREADS}] \
#             --read-validation-stringency LENIENT \
#             --create-output-bam-index true \
#             --create-output-bam-splitting-index false \
#             --conf spark.executor.cores=${SPARK_THREADS} \
#             --conf spark.executor.memory=${SPARK_EXECUTOR_MEMORY}g \
#             --conf spark.driver.memory=${SPARK_DRIVER_MEMORY}g \
#             --conf spark.serializer=org.apache.spark.serializer.KryoSerializer \
#             --conf spark.kryoserializer.buffer=64m \
#             --conf spark.kryoserializer.buffer.max=1024m \
#             --conf spark.hadoop.mapreduce.input.fileinputformat.split.minsize=0; then
#             touch "${FLAG_DIR}/${SAMPLE_NAME}_MarkDuplicates.DONE" && rm -f "${FLAG_DIR}/${SAMPLE_NAME}_MarkDuplicates.FAIL"
#         else
#             touch "${FLAG_DIR}/${SAMPLE_NAME}_MarkDuplicates.FAIL"
#             exit 1
#         fi
#     fi
# ) &> ${OUTPUT_DIR}/logs/02_a_MarkDuplicates.log
# print_elapsed_time "$DEDUP_START"

### Step 2a: Mark Duplicates... ###
DEDUP_START=$(date +%s); echo -ne "[`date`]\tStep 2a: Marking Duplicate Reads... "
(
    if [[ ! -f "${FLAG_DIR}/${SAMPLE_NAME}_MarkDuplicates.DONE" ]]; then
        if bash ${SCRIPTS}/02_a_MarkDuplicates.sh ${OUTPUT_DIR}/bam/${SAMPLE_NAME}.qgrouped.bam ${OUTPUT_DIR}/bam/${SAMPLE_NAME}.dedup.bam; then
            cp ${OUTPUT_DIR}/bam/${SAMPLE_NAME}.dedup_metrics.txt ${OUTPUT_DIR}/qc_metrics/ && \
            touch "${FLAG_DIR}/${SAMPLE_NAME}_MarkDuplicates.DONE" && rm -f "${FLAG_DIR}/${SAMPLE_NAME}_MarkDuplicates.FAIL"
        else
            touch "${FLAG_DIR}/${SAMPLE_NAME}_MarkDuplicates.FAIL"
            exit 1
        fi
    fi
) &> ${OUTPUT_DIR}/logs/02_a_MarkDuplicates.log
print_elapsed_time "$DEDUP_START"

### Step 2b: Chromosomes Splitting... ###
CHROM_SPLIT_START=$(date +%s); echo -ne "[`date`]\tStep 2b: Chromosomes Splitting... "
(
    if [[ ! -f "${FLAG_DIR}/${SAMPLE_NAME}_ChromosomeSplit.DONE" ]]; then
        if (
            for i in "${CHROMOSOMES[@]}"; do
                ${SAMTOOLS} view -@ ${THREADS_PER_CHR} -b ${OUTPUT_DIR}/bam/${SAMPLE_NAME}.dedup.bam chr${i} > ${OUTPUT_DIR}/bam/${SAMPLE_NAME}.dedup.chr${i}.bam && \
                ${SAMTOOLS} index ${OUTPUT_DIR}/bam/${SAMPLE_NAME}.dedup.chr${i}.bam &
            done
            wait
        ); then
            touch "${FLAG_DIR}/${SAMPLE_NAME}_ChromosomeSplit.DONE" && rm -f "${FLAG_DIR}/${SAMPLE_NAME}_ChromosomeSplit.FAIL"
        else
            touch "${FLAG_DIR}/${SAMPLE_NAME}_ChromosomeSplit.FAIL"
            exit 1
        fi
    fi
) &> ${OUTPUT_DIR}/logs/02_b_ChromosomesSplitting.log
print_elapsed_time "$CHROM_SPLIT_START"

### Steps 3-7: BQSR, Exonic Capturing, Variant Calling, Filtering, and Phasing (per chromosome)... ###
BQSR_START=$(date +%s)
echo -ne "[`date`]\tSteps 3-7: BQSR, Exonic Capture, VC, Filtering, and Phasing (per chr)..."
(
for i in "${CHROMOSOMES[@]}"; do
    (
        if [[ ! -f "${FLAG_DIR}/${SAMPLE_NAME}_chr${i}_VariantPipeline.DONE" ]]; then
            if (
                ${JAVA_BIN} ${JAVA_OPTIONS} -jar ${GATK_LOCAL_JAR} BaseRecalibrator \
                    --input ${OUTPUT_DIR}/bam/${SAMPLE_NAME}.dedup.chr${i}.bam \
                    --output ${OUTPUT_DIR}/qc_metrics/${SAMPLE_NAME}.bqsr_data.chr${i}.table \
                    --reference ${REF} \
                    --known-sites ${KNOWN_SITES_1}.chr${i}.vcf.gz \
                    --known-sites ${KNOWN_SITES_2}.chr${i}.vcf.gz \
                    --intervals chr${i} \
                    --tmp-dir ${TMP_DIR} &> ${OUTPUT_DIR}/logs/03_a_BaseRecalibrator_chr${i}.log

                ${JAVA_BIN} ${JAVA_OPTIONS} -jar ${GATK_LOCAL_JAR} ApplyBQSR \
                    --input ${OUTPUT_DIR}/bam/${SAMPLE_NAME}.dedup.chr${i}.bam \
                    --output ${OUTPUT_DIR}/bam/${SAMPLE_NAME}.bqsr.chr${i}.bam \
                    --reference ${REF} \
                    --bqsr-recal-file ${OUTPUT_DIR}/qc_metrics/${SAMPLE_NAME}.bqsr_data.chr${i}.table \
                    --intervals chr${i} \
                    --preserve-qscores-less-than 6 \
                    --use-original-qualities false \
                    --global-qscore-prior -1.0 \
                    --interval-set-rule UNION \
                    --interval-padding 0 \
                    --interval-exclusion-padding 0 \
                    --interval-merging-rule ALL \
                    --read-validation-stringency SILENT \
                    --disable-sequence-dictionary-validation false \
                    --use-jdk-deflater false \
                    --use-jdk-inflater false \
                    --gcs-max-retries 20 \
                    --gcs-project-for-requester-pays \
                    --disable-tool-default-read-filters \
                    --tmp-dir ${TMP_DIR} &> ${OUTPUT_DIR}/logs/03_b_ApplyBQSR_chr${i}.log

                ( ${SAMTOOLS} view -@ ${THREADS} -b -L ${INTERVALS}_chr${i}.bed ${OUTPUT_DIR}/bam/${SAMPLE_NAME}.bqsr.chr${i}.bam > ${OUTPUT_DIR}/bam/${SAMPLE_NAME}.exonic.chr${i}.bam
                ${SAMTOOLS} index ${OUTPUT_DIR}/bam/${SAMPLE_NAME}.exonic.chr${i}.bam ) &> ${OUTPUT_DIR}/logs/04_ExonicCapturing_chr${i}.log

                ${JAVA_BIN} ${JAVA_OPTIONS} -jar ${GATK_LOCAL_JAR} HaplotypeCaller \
                    --reference ${REF} \
                    --input ${OUTPUT_DIR}/bam/${SAMPLE_NAME}.exonic.chr${i}.bam \
                    --output ${OUTPUT_DIR}/vcf/${SAMPLE_NAME}.raw.chr${i}.vcf.gz \
                    --native-pair-hmm-threads ${THREADS_PER_CHR} \
                    --intervals chr${i} \
                    --smith-waterman JAVA \
                    --tmp-dir ${TMP_DIR} &> ${OUTPUT_DIR}/logs/05_VariantCalling_chr${i}.log

                (${BCFTOOLS} view --threads ${THREADS_PER_CHR} ${OUTPUT_DIR}/vcf/${SAMPLE_NAME}.raw.chr${i}.vcf.gz | \
                    ${BCFTOOLS} filter -e 'ALT="*" || QUAL<30 || INFO/DP<20 || QD<2 || GQ<10 || (TYPE="snp" && (SOR>3 || FS>60 || MQ<40 || MQRankSum<-12.5 || ReadPosRankSum<-8)) || (TYPE="indel" && (MQ<60 || SOR > 10 || FS>200 || ReadPosRankSum<-20))' | \
                    ${BCFTOOLS} norm -m-both --threads ${THREADS_PER_CHR} -Oz -o ${OUTPUT_DIR}/vcf/${SAMPLE_NAME}.hard-filtered.chr${i}.vcf.gz && \
                    ${TABIX} ${OUTPUT_DIR}/vcf/${SAMPLE_NAME}.hard-filtered.chr${i}.vcf.gz ) &> ${OUTPUT_DIR}/logs/06_HardFiltering_chr${i}.log

                whatshap phase --output ${OUTPUT_DIR}/vcf/${SAMPLE_NAME}.phased.chr${i}.vcf.gz \
                    --reference ${REF} --chromosome chr${i} \
                    ${OUTPUT_DIR}/vcf/${SAMPLE_NAME}.hard-filtered.chr${i}.vcf.gz \
                    ${OUTPUT_DIR}/bam/${SAMPLE_NAME}.exonic.chr${i}.bam &> ${OUTPUT_DIR}/logs/07_Phasing_chr${i}.log
            ); then
                touch "${FLAG_DIR}/${SAMPLE_NAME}_chr${i}_VariantPipeline.DONE" && rm -f "${FLAG_DIR}/${SAMPLE_NAME}_chr${i}_VariantPipeline.FAIL"
            else
                touch "${FLAG_DIR}/${SAMPLE_NAME}_chr${i}_VariantPipeline.FAIL"
            fi
        fi
    ) &
done
wait
)
print_elapsed_time "$BQSR_START"

### Step 8: Merging Chromosomes... ###
MERGE_START=$(date +%s); echo -ne "[`date`]\tStep 8: Chromosomes Merging... "
(
    if [[ ! -f "${FLAG_DIR}/${SAMPLE_NAME}_MergeChromosomes.DONE" ]]; then
        if (
            ${SAMTOOLS} cat -o ${OUTPUT_DIR}/bam/${SAMPLE_NAME}.bam   $(ls -v ${OUTPUT_DIR}/bam/${SAMPLE_NAME}.bqsr.chr*.bam) && ${SAMTOOLS} index ${OUTPUT_DIR}/bam/${SAMPLE_NAME}.bam     &
            ${SAMTOOLS} cat -o ${OUTPUT_DIR}/bam/${SAMPLE_NAME}.exonic.bam $(ls -v ${OUTPUT_DIR}/bam/${SAMPLE_NAME}.exonic.chr*.bam) && ${SAMTOOLS} index ${OUTPUT_DIR}/bam/${SAMPLE_NAME}.exonic.bam &
            ${BCFTOOLS} concat --threads ${THREADS} -Oz -o ${OUTPUT_DIR}/vcf/${SAMPLE_NAME}.phased.vcf.gz $(ls -v ${OUTPUT_DIR}/vcf/${SAMPLE_NAME}.phased.chr*.vcf.gz) && ${TABIX} ${OUTPUT_DIR}/vcf/${SAMPLE_NAME}.phased.vcf.gz &
            ${BCFTOOLS} concat --threads ${THREADS} -Oz -o ${OUTPUT_DIR}/vcf/${SAMPLE_NAME}.raw.vcf.gz    $(ls -v ${OUTPUT_DIR}/vcf/${SAMPLE_NAME}.raw.chr*.vcf.gz)    && ${TABIX} ${OUTPUT_DIR}/vcf/${SAMPLE_NAME}.raw.vcf.gz    &
            wait

            ${BCFTOOLS} view -o ${OUTPUT_DIR}/vcf/${SAMPLE_NAME}.vcf.gz -Oz -R ${INTERVALS_20bp} --threads ${THREADS} ${OUTPUT_DIR}/vcf/${SAMPLE_NAME}.phased.vcf.gz && ${TABIX} ${OUTPUT_DIR}/vcf/${SAMPLE_NAME}.vcf.gz

            # Rscript ${SCRIPTS}/calc_cn.R --bam ${OUTPUT_DIR}/bam/${SAMPLE_NAME}.exonic.bam --bed ${INTERVALS_20bp} --output ${OUTPUT_DIR}/qc_metrics/${SAMPLE_NAME} &
            # python3 ${SCRIPTS}/wes_qc.py --bam ${OUTPUT_DIR}/bam/${SAMPLE_NAME}.exonic.bam --vcf ${OUTPUT_DIR}/vcf/${SAMPLE_NAME}.vcf.gz --out ${OUTPUT_DIR}/qc_metrics/${SAMPLE_NAME}_QC.txt --bed ${INTERVALS_20bp} &
            python3 ${SCRIPTS}/wes_qc_report.py --bam ${OUTPUT_DIR}/bam/${SAMPLE_NAME}.exonic.bam --vcf ${OUTPUT_DIR}/vcf/${SAMPLE_NAME}.vcf.gz --bed ${INTERVALS_20bp} --sample ${SAMPLE_NAME} --outdir ${OUTPUT_DIR}/qc_metrics/ --threads ${BWA_THREADS} &
        ); then
            touch "${FLAG_DIR}/${SAMPLE_NAME}_MergeChromosomes.DONE" && rm -f "${FLAG_DIR}/${SAMPLE_NAME}_MergeChromosomes.FAIL"
        else
            touch "${FLAG_DIR}/${SAMPLE_NAME}_MergeChromosomes.FAIL"
            exit 1
        fi
    fi
) &> ${OUTPUT_DIR}/logs/08_ChromosomesMerging.log
print_elapsed_time "$MERGE_START"

### Step 9: Gender Determination... ###
echo -ne "[`date`]\tStep 9: Sex Determination... "
(
    if [[ ! -f "${FLAG_DIR}/${SAMPLE_NAME}_GenderDetermination.DONE" ]]; then
        if python3 ${SCRIPTS}/gender_determination.py ${OUTPUT_DIR}/bam/${SAMPLE_NAME}.exonic.bam ${OUTPUT_DIR}/qc_metrics/${SAMPLE_NAME}.gender_determination.txt; then
            touch "${FLAG_DIR}/${SAMPLE_NAME}_GenderDetermination.DONE" && rm -f "${FLAG_DIR}/${SAMPLE_NAME}_GenderDetermination.FAIL"
        else
            touch "${FLAG_DIR}/${SAMPLE_NAME}_GenderDetermination.FAIL"
            exit 1
        fi
    fi
) &> ${OUTPUT_DIR}/logs/09_GenderDetermination.log

GENDER=$(cat ${OUTPUT_DIR}/qc_metrics/${SAMPLE_NAME}.gender_determination.txt | grep -oP "Gender:\s\K(.*)")
echo "(${GENDER})"

# ### Step 10: Annotation... ###
# GENEBE_START=$(date +%s); echo -ne "[`date`]\tStep 10: GeneBe Annotation... "
# (
#     if [[ ! -f "${FLAG_DIR}/${SAMPLE_NAME}_Annotation.DONE" ]]; then
#         if (
#             GENDER=$(cat ${OUTPUT_DIR}/qc_metrics/${SAMPLE_NAME}.gender_determination.txt | grep -oP "Gender:\s\K(.*)")
#             python3 ${SCRIPTS}/annotation_2_htmls.py ${OUTPUT_DIR}/vcf/${SAMPLE_NAME}.vcf.gz --output ${OUTPUT_DIR}/annotation/${SAMPLE_NAME} --gender ${GENDER} \
#                     --hpo-data ${SCRIPTS}/gene_hpo_omim.tsv --genes-phenotypes ${SCRIPTS}/genes_to_all_phenotypes.tsv --patient-phenotype "${HPO}"
#         ); then
#             touch "${FLAG_DIR}/${SAMPLE_NAME}_Annotation.DONE" && rm -f "${FLAG_DIR}/${SAMPLE_NAME}_Annotation.FAIL"
#         else
#             touch "${FLAG_DIR}/${SAMPLE_NAME}_Annotation.FAIL"
#         fi
#     fi
# ) &> ${OUTPUT_DIR}/logs/10_Annotation.log
# print_elapsed_time "$GENEBE_START"

# ### Step 11: CNV Analysis... ###
# CNV_START=$(date +%s); echo -ne "[`date`]\tStep 11: CNV Analysis... "
# (
#     if [[ ! -f "${FLAG_DIR}/${SAMPLE_NAME}_CNVAnalysis.DONE" ]]; then
#         if (
#             GENDER=$(cat ${OUTPUT_DIR}/qc_metrics/${SAMPLE_NAME}.gender_determination.txt | grep -oP "Gender:\s\K(.*)")
#             bash ${SCRIPTS}/CNV_analysis_multi_bin_parallel.sh ${OUTPUT_DIR}/bam/${SAMPLE_NAME}.bam ${GENDER} ${OUTPUT_DIR}/cnv
#         ); then
#             touch "${FLAG_DIR}/${SAMPLE_NAME}_CNVAnalysis.DONE" && rm -f "${FLAG_DIR}/${SAMPLE_NAME}_CNVAnalysis.FAIL"
#         else
#             touch "${FLAG_DIR}/${SAMPLE_NAME}_CNVAnalysis.FAIL"
#         fi
#     fi
# ) &> ${OUTPUT_DIR}/logs/11_CNV_Analysis.log
# print_elapsed_time "$CNV_START"

# ### Step 12: Repeats Expansion Detection... ###
# ExpansionHunter=$(date +%s); echo -ne "[`date`]\tStep 12: Repeats Expansion Detection... "
# (
#     if [[ ! -f "${FLAG_DIR}/${SAMPLE_NAME}_ExpansionHunter.DONE" ]]; then
#         if (
#             GENDER=$(cat ${OUTPUT_DIR}/qc_metrics/${SAMPLE_NAME}.gender_determination.txt | grep -oP "Gender:\s\K(.*)")
#             ${EXPANSION_HUNTER} --reads ${OUTPUT_DIR}/bam/${SAMPLE_NAME}.bam --sex ${GENDER,,} --reference ${REF} --variant-catalog ${EXPANSION_CATALOG} --output-prefix ${OUTPUT_DIR}/expansions/${SAMPLE_NAME}_ExpansionHunter --log-level error
#             (echo -e "CHROM\tSTART\tEND\tREF\tALT\tFILTER\tINFO_RU\tINFO_VARID\tINFO_REPID\tGT\tLC\tSO"; ${BCFTOOLS} query -i 'FILTER == "PASS" & ALT != "." && FORMAT/LC > 20' -f '%CHROM\t%POS\t%INFO/END\t%INFO/REF\t%ALT\t%FILTER\t%INFO/RU\t%INFO/VARID\t%INFO/REPID\t[%GT\t%LC\t%SO]\n' ${OUTPUT_DIR}/expansions/${SAMPLE_NAME}_ExpansionHunter.vcf) | sed -E 's/STR|[<>]//g' > ${OUTPUT_DIR}/expansions/${SAMPLE_NAME}_ExpansionHunter.tsv
#             rm ${OUTPUT_DIR}/expansions/${SAMPLE_NAME}_ExpansionHunter_realigned.bam
#         ); then
#             touch "${FLAG_DIR}/${SAMPLE_NAME}_ExpansionHunter.DONE" && rm -f "${FLAG_DIR}/${SAMPLE_NAME}_ExpansionHunter.FAIL"
#         else
#             touch "${FLAG_DIR}/${SAMPLE_NAME}_ExpansionHunter.FAIL"
#         fi
#     fi
# ) &> ${OUTPUT_DIR}/logs/12_ExpansionHunter.log
# print_elapsed_time "$ExpansionHunter"

### Step 13: Cleaning up... ###
CLEANUP_START=$(date +%s); echo -ne "[`date`]\tStep 13: Cleaning up... "
(
    if [[ ! -f "${FLAG_DIR}/${SAMPLE_NAME}_Cleanup.DONE" ]]; then
        if (
            # Cleaning up the bam and vcf files
            rm ${OUTPUT_DIR}/bam/${SAMPLE_NAME}.qgrouped.bam
            rm ${OUTPUT_DIR}/bam/${SAMPLE_NAME}.dedup* &
            rm ${OUTPUT_DIR}/bam/${SAMPLE_NAME}.*chr* &
            rm ${OUTPUT_DIR}/vcf/${SAMPLE_NAME}.*chr* &
            rm ${OUTPUT_DIR}/vcf/${SAMPLE_NAME}.phased* &

            # Collecting logs for the per-chromosome processes
            cat $(ls -v ${OUTPUT_DIR}/logs/03_a_BaseRecalibrator_chr*.log) > ${OUTPUT_DIR}/logs/03_a_BaseRecalibrator.log && rm ${OUTPUT_DIR}/logs/03_a_BaseRecalibrator_chr*.log &
            cat $(ls -v ${OUTPUT_DIR}/logs/03_b_ApplyBQSR_chr*.log) > ${OUTPUT_DIR}/logs/03_b_ApplyBQSR.log && rm ${OUTPUT_DIR}/logs/03_b_ApplyBQSR_chr*.log &
            cat $(ls -v ${OUTPUT_DIR}/logs/04_ExonicCapturing_chr*.log) > ${OUTPUT_DIR}/logs/04_ExonicCapturing.log && rm ${OUTPUT_DIR}/logs/04_ExonicCapturing_chr*.log &
            cat $(ls -v ${OUTPUT_DIR}/logs/05_VariantCalling_chr*.log) > ${OUTPUT_DIR}/logs/05_VariantCalling.log && rm ${OUTPUT_DIR}/logs/05_VariantCalling_chr*.log &
            cat $(ls -v ${OUTPUT_DIR}/logs/06_HardFiltering_chr*.log) > ${OUTPUT_DIR}/logs/06_HardFiltering.log && rm ${OUTPUT_DIR}/logs/06_HardFiltering_chr*.log &
            cat $(ls -v ${OUTPUT_DIR}/logs/07_Phasing_chr*.log) > ${OUTPUT_DIR}/logs/07_Phasing.log && rm ${OUTPUT_DIR}/logs/07_Phasing_chr*.log &

            # Cleaning up the QC processes
            rm ${OUTPUT_DIR}/qc_metrics/${SAMPLE_NAME}.bqsr_data.chr*.table ${OUTPUT_DIR}/qc_metrics/*_fastqc.zip &

            wait
        ); then
            touch "${FLAG_DIR}/${SAMPLE_NAME}_Cleanup.DONE" && rm -f "${FLAG_DIR}/${SAMPLE_NAME}_Cleanup.FAIL"
        else
            touch "${FLAG_DIR}/${SAMPLE_NAME}_Cleanup.FAIL"
            exit 1
        fi
    fi
) &> ${OUTPUT_DIR}/logs/13_CleaningUp.log
print_elapsed_time "$CLEANUP_START"

grep -iP "error|warn|fail|exception|critical|fatal|trace|stack" ${OUTPUT_DIR}/logs/*.log | cut -d' ' -f2- | sort | uniq >> ${OUTPUT_DIR}/${SAMPLE_NAME}.stderr.log

if ! ls "${FLAG_DIR}/" | grep -q "FAIL" && rmdir "${TMP_DIR}"; then
    # cp ${OUTPUT_DIR}/annotation/${SAMPLE_NAME}_SNVs.html ${OUTPUT_DIR}/annotation/${SAMPLE_NAME}_gene_counts.tsv \
    #    ${OUTPUT_DIR}/cnv/${SAMPLE_NAME}_CNVs.html ${OUTPUT_DIR}/qc_metrics/${SAMPLE_NAME}_QC.pdf \
    #    ${OUTPUT_DIR}/final && \
       touch "${OUTPUT_DIR}/analysis_complete.txt" && echo -ne "[$(date)]\tPipeline complete. GoodBye! "
else
    echo -ne "[$(date)]\tSome errors may have occurred. "
fi
print_elapsed_time "$START"

# Deactivate the virtual environment (if activated)
[[ -f "${PIPELINE_DIR}/venv/bin/activate" ]] && deactivate
