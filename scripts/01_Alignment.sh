set -o pipefail   # a crashed bwa-mem2 must fail the step, not leave a truncated "valid" BAM

R1=$1
R2=$2
REF=$3
OUT_BAM=$4

# Sample name extraction
SAMPLE_NAME="$(basename "${R1}" | cut -d'_' -f1)"

# Directories
SCRIPTS="$(dirname "$(readlink -f "$0")")"
PIPELINE_DIR="$(dirname $SCRIPTS)"

SAMTOOLS="${PIPELINE_DIR}/tools/samtools-1.22.1/samtools"
[[ -f $SAMTOOLS ]] || { echo "ERROR: SAMtools executable not found!" >&2; exit 1; }

BWA_MEM2="${PIPELINE_DIR}/tools/bwa-mem2-2.2.1_x64-linux/bwa-mem2"
[[ -f $BWA_MEM2 ]] || { echo "ERROR: BWA-MEM2 executable not found!" >&2; exit 1; }

for v in BWA_MEM2 SAMTOOLS REF R1 R2 SAMPLE_NAME; do
    [[ -n ${!v:-} ]] || { echo "ERROR: \$$v is not set" >&2; exit 1; }
done
[[ -x $BWA_MEM2 ]] || { echo "ERROR: bwa-mem2 not executable: $BWA_MEM2" >&2; exit 1; }
[[ -x $SAMTOOLS ]] || { echo "ERROR: samtools not executable: $SAMTOOLS" >&2; exit 1; }
[[ -f $R1 && -f $R2 ]] || { echo "ERROR: FASTQ not found: $R1 / $R2" >&2; exit 1; }

BWA_MB_PER_THREAD=${BWA_MB_PER_THREAD:-150}
VIEW_THREADS=${VIEW_THREADS:-2}

### Cores: samtools view only parses text and compresses at -l 1, so bwa-mem2 gets
### every core except its own reader thread and samtools' parser.
CORES=${TOTAL_THREADS:-$(nproc)}
BWA_THREADS=$(( CORES - 2 ))
if (( BWA_THREADS < 1 )); then BWA_THREADS=1; fi
if (( VIEW_THREADS > CORES )); then VIEW_THREADS=$CORES; fi

### Memory: nothing to size, just make sure bwa-mem2 fits.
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
if [[ -z ${INDEX_MB:-} ]]; then
    index_bytes=0
    for ext in 0123 amb ann bwt.2bit.64 pac; do
        [[ -f ${REF}.${ext} ]] || { echo "ERROR: bwa-mem2 index file missing: ${REF}.${ext} (run: bwa-mem2 index ${REF})" >&2; exit 1; }
        index_bytes=$(( index_bytes + $(stat -c %s "${REF}.${ext}") ))
    done
    INDEX_MB=$(( index_bytes / 1048576 + 1 ))
fi
BWA_MB=$(( INDEX_MB + BWA_MB_PER_THREAD * BWA_THREADS + 1024 ))
if (( AVAIL_MB < BWA_MB )); then
    echo "ERROR: only ${AVAIL_MB} MB free; bwa-mem2 needs ~${BWA_MB} MB (index ${INDEX_MB} MB + ${BWA_THREADS} threads)." >&2
    exit 1
fi

mkdir -p "$(dirname "$OUT_BAM")"

### Commands ###
read -r -a BWA_EXTRA <<< "${BWA_EXTRA_OPTS:-}"
bwa_cmd=(
    "$BWA_MEM2" mem -t "$BWA_THREADS" "${BWA_EXTRA[@]}"
    -R "@RG\tID:${SAMPLE_NAME}\tSM:${SAMPLE_NAME}\tPL:MGI"
    "$REF" "$R1" "$R2"
)
view_cmd=( "$SAMTOOLS" view -@ "$VIEW_THREADS" -b --output-fmt-option level=1 -o "$OUT_BAM" - )

echo "[align] cores=${CORES} -> bwa-mem2 -t ${BWA_THREADS}, view -@ ${VIEW_THREADS} | free RAM=${AVAIL_MB} MB, bwa-mem2 needs ~${BWA_MB} MB (index ${INDEX_MB}) | out=${OUT_BAM}" >&2

if [[ ${DRY_RUN:-0} == 1 ]]; then
    printf '{ printf "@HD\\tVN:1.6\\tGO:query\\n"; '; printf '%q ' "${bwa_cmd[@]}"; echo "; } \\"
    printf '  | '; printf '%q ' "${view_cmd[@]}"; echo
    exit 0
fi

### Run ###
# bwa-mem2 writes no @HD line; declare the grouping (GO:query, per the SAM spec) as the
# first header line so downstream tools can see the BAM is already grouped by read name.
rc=0
{ printf '@HD\tVN:1.6\tGO:query\n'; "${bwa_cmd[@]}"; } | "${view_cmd[@]}" || rc=$?
if (( rc != 0 )); then
    echo "ERROR: alignment failed for ${SAMPLE_NAME} (exit ${rc}); removing the partial BAM" >&2
    rm -f "$OUT_BAM"
    exit "$rc"
fi