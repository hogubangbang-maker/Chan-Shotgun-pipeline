#!/bin/bash
# === 02 Host removal: bowtie2 vs 돼지 genome (샘플 병렬) ===
# 두 mate가 모두 host에 붙지 않은 pair만 남김 (samtools -f 12)
# Input:  $PROJECT/00_shared/01_read_qc/fastp/<SAMPLE>_R{1,2}.fastp.fastq.gz
# Output: $PROJECT/00_shared/01_read_qc/host_removal/<SAMPLE>_clean_R{1,2}.fastq.gz

set -eo pipefail
REPO=$(cd "$(dirname "$0")/../.." && pwd)
source "$REPO/config.sh"
: "${PROJECT:?ERROR: export PROJECT=/path/to/project}"
[ -f "$HOST_BT2_IDX.rev.1.bt2" ] || [ -f "$HOST_BT2_IDX.rev.1.bt2l" ] \
    || { echo "ERROR: bowtie2 index 없음: $HOST_BT2_IDX" >&2; exit 1; }

JOBS=${JOBS:-4}                   # 동시에 처리할 샘플 수
BT2_THREADS=${BT2_THREADS:-12}    # 샘플당 bowtie2 thread
BT2_OPTS=${BT2_OPTS:---sensitive}

export IN_DIR=$PROJECT/00_shared/01_read_qc/fastp
export OUT_DIR=$PROJECT/00_shared/01_read_qc/host_removal
export HOST_BT2_IDX BT2_THREADS BT2_OPTS
mkdir -p "$OUT_DIR"
activate_env "$ENV_BOWTIE2"

run_host_removal () {
    set -o pipefail
    s=$(basename "$1" _R1.fastp.fastq.gz); o=$OUT_DIR/$s
    [ -f "${o}_clean_R2.fastq.gz" ] && { echo "$s already done"; return 0; }
    # -f 12: 두 mate 모두 unmapped  / --mm: index 메모리 공유
    bowtie2 $BT2_OPTS --mm -p "$BT2_THREADS" -x "$HOST_BT2_IDX" \
        -1 "$1" -2 "$IN_DIR/${s}_R2.fastp.fastq.gz" 2> "$o.bowtie2.log" \
    | samtools fastq -@ 2 -f 12 -n -0 /dev/null -s /dev/null \
        -1 "${o}_clean_R1.tmp.fastq.gz" -2 "${o}_clean_R2.tmp.fastq.gz" - 2> "$o.samtools.log" \
    && mv "${o}_clean_R1.tmp.fastq.gz" "${o}_clean_R1.fastq.gz" \
    && mv "${o}_clean_R2.tmp.fastq.gz" "${o}_clean_R2.fastq.gz" \
    && echo "$s done" || { echo "$s FAIL (log: $o.bowtie2.log)"; return 1; }
}
export -f run_host_removal

printf '%s\0' "$IN_DIR"/*_R1.fastp.fastq.gz \
    | xargs -0 -P "$JOBS" -n 1 bash -c 'run_host_removal "$1"' _
echo "[$(date '+%F %T')] DONE"
