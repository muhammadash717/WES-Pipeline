#!/usr/bin/env bash
#
# dedup.sh - GATK MarkDuplicatesSpark (local mode) with machine-adaptive resources.
#
# Usage: dedup.sh <input.bam> <output.bam>
#
# Everything is derived from the machine at launch time. Optional overrides:
#   THREAD_PCT=95            % of cores used as Spark task threads
#   HEAP_PCT=70              % of currently available RAM given to the JVM heap
#   MIN_HEAP_GB_PER_THREAD=2 threads are capped so each one gets at least this much heap
#   TMP_BASE=<dir>           scratch location for shuffle spill / temp files
#                            (default: output dir; point at local NVMe if output is on a slow disk)
#   JAVA_EXTRA_OPTS="..."    extra JVM flags, e.g. "-XX:+UseParallelGC"
#   JAVA_BIN, GATK_LOCAL_JAR tool locations
#   TOTAL_THREADS, AVAIL_MB  pin the detected machine size (shared nodes, testing)
#   DRY_RUN=1                print the resolved resources and command, then exit

set -euo pipefail

if [[ $# -ne 2 ]]; then
    echo "Usage: $0 <input.bam> <output.bam>" >&2
    exit 1
fi

input_bam=$1
output=$2

[[ -f $input_bam ]]      || { echo "ERROR: input BAM not found: $input_bam" >&2; exit 1; }

# Sample name extraction
SAMPLE_NAME="$(basename "${input_bam}" | cut -d'.' -f1)"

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

# Directories
SCRIPTS="$(dirname "$(readlink -f "$0")")"
PIPELINE_DIR="$(dirname $SCRIPTS)"
RESULTS_DIR="${PIPELINE_DIR}/results"
OUTPUT_DIR="${RESULTS_DIR}/${SAMPLE_NAME}"
TMP_DIR="${OUTPUT_DIR}/tmp"
FLAG_DIR="${OUTPUT_DIR}/flags"

JAVA_BIN=$(find_java_21) || { echo "ERROR: Java 21 not found. Please install Java 21 or set JAVA_HOME." >&2; exit 1; }
[[ -x $JAVA_BIN ]]       || { echo "ERROR: Java not found or not executable: $JAVA_BIN" >&2; exit 1; }

GATK_LOCAL_JAR="${PIPELINE_DIR}/tools/gatk-4.6.1.0/gatk-package-4.6.1.0-local.jar"
[[ -f $GATK_LOCAL_JAR ]] || { echo "ERROR: GATK jar not found: $GATK_LOCAL_JAR" >&2; exit 1; }

THREAD_PCT=${THREAD_PCT:-95}
HEAP_PCT=${HEAP_PCT:-70}
MIN_HEAP_GB_PER_THREAD=${MIN_HEAP_GB_PER_THREAD:-2}

### Resources (computed at launch, scale with the machine) ###
TOTAL_THREADS=${TOTAL_THREADS:-$(nproc)}

# Available RAM in MB (MemAvailable already counts reclaimable page cache),
# clamped by the cgroup limit when running inside a container / Slurm job.
if [[ -z ${AVAIL_MB:-} ]]; then
    AVAIL_MB=$(awk '/^MemAvailable:/ {print int($2/1024)}' /proc/meminfo)
    for f in /sys/fs/cgroup/memory.max /sys/fs/cgroup/memory/memory.limit_in_bytes; do
        [[ -r $f ]] || continue
        lim=$(<"$f")
        [[ $lim =~ ^[0-9]+$ ]] || continue
        lim_mb=$(( lim / 1048576 ))
        if (( lim_mb < AVAIL_MB )); then AVAIL_MB=$lim_mb; fi
    done
fi

# JVM heap. In Spark local mode the driver JVM *is* the executor, so -Xmx is the
# only memory setting that matters. The remainder is left for off-heap/native
# memory (GC structures, thread stacks, compression buffers) and the OS page
# cache, which the shuffle spill and BAM I/O rely on.
HEAP_MB=$(( AVAIL_MB * HEAP_PCT / 100 ))
HEAP_GB=$(( HEAP_MB / 1024 ))

# Spark task slots (local[N]): a share of the cores, capped so each concurrent
# task keeps a reasonable slice of the heap on memory-poor machines.
SPARK_THREADS=$(( TOTAL_THREADS * THREAD_PCT / 100 ))
MAX_BY_MEM=$(( HEAP_GB / MIN_HEAP_GB_PER_THREAD ))
if (( SPARK_THREADS > MAX_BY_MEM )); then SPARK_THREADS=$MAX_BY_MEM; fi
if (( SPARK_THREADS < 1 )); then SPARK_THREADS=1; fi

if (( HEAP_GB < 8 )); then
    echo "WARNING: only ${HEAP_GB} GB of heap available; MarkDuplicatesSpark will be slow or may fail." >&2
fi

### Scratch space (unique per run, removed on exit) ###

TMP_BASE=${TMP_BASE:-$(dirname "$output")}
mkdir -p "$TMP_BASE" "$(dirname "$output")"
WORK_DIR=$(mktemp -d "${TMP_BASE%/}/.dedup_tmp.XXXXXX")
trap 'rm -rf "$WORK_DIR"' EXIT

### Command ###

JAVA_OPTS=(
    "-Xmx${HEAP_MB}m"
    -Dsamjdk.use_async_io_read_samtools=true
    -Dsamjdk.use_async_io_write_samtools=true
    -Dsamjdk.use_async_io_write_tribble=false
    -Dsamjdk.compression_level=2
)
read -r -a EXTRA_JAVA_OPTS <<< "${JAVA_EXTRA_OPTS:-}"

cmd=(
    "$JAVA_BIN" "${JAVA_OPTS[@]}" "${EXTRA_JAVA_OPTS[@]}"
    -jar "$GATK_LOCAL_JAR" MarkDuplicatesSpark
    --input "$input_bam"
    --output "$output"
    --metrics-file "${output%.*}"
    --tmp-dir "$WORK_DIR"
    --conf "spark.local.dir=$WORK_DIR"
    --spark-master "local[${SPARK_THREADS}]"
    --read-validation-stringency LENIENT
    --create-output-bam-index true
    --create-output-bam-splitting-index false
    --conf spark.serializer=org.apache.spark.serializer.KryoSerializer
    --conf spark.kryoserializer.buffer=64m
    --conf spark.kryoserializer.buffer.max=1024m
    --conf spark.hadoop.mapreduce.input.fileinputformat.split.minsize=0
)

echo "[dedup] cores=${TOTAL_THREADS} -> spark threads=${SPARK_THREADS} | avail RAM=${AVAIL_MB} MB -> heap=${HEAP_MB} MB | tmp=${WORK_DIR}" >&2

if [[ ${DRY_RUN:-0} == 1 ]]; then
    printf '%q ' "${cmd[@]}"; echo
    exit 0
fi

### Step 2a: Mark Duplicates ###
"${cmd[@]}"