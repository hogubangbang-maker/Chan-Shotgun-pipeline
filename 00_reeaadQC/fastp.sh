#!/bin/bash
# === 01 fastp: Illumina read trimming (샘플 병렬) ===
# 사전: conda activate fastp
# Input:  $PROJECT/00_input/reads/<SAMPLE>_R{1,2}.fastq.gz
# Output: $PROJECT/00_shared/01_read_qc/fastp/<SAMPLE>_R{1,2}.fastp.fastq.gz (+ .json .html .log)

set -eo pipefail
: "${PROJECT:?ERROR: export PROJECT=/path/to/project}"
JOBS=${JOBS:-8}          # 동시에 처리할 샘플 수
THREADS=${THREADS:-4}    # 샘플당 thread
MIN_LEN=${MIN_LEN:-50}   # 이보다 짧은 read 제거

export IN_DIR=$PROJECT/00_input/reads
export OUT_DIR=$PROJECT/00_shared/01_read_qc/fastp
export THREADS MIN_LEN
mkdir -p "$OUT_DIR"

run_fastp () {
    s=$(basename "$1" _R1.fastq.gz); o=$OUT_DIR/$s
    [ -f "${o}_R2.fastp.fastq.gz" ] && { echo "$s already done"; return 0; }
    fastp -i "$1" -I "$IN_DIR/${s}_R2.fastq.gz" \
        -o "${o}_R1.tmp.fastq.gz" -O "${o}_R2.tmp.fastq.gz" \
        --json "$o.json" --html "$o.html" \
        -w "$THREADS" --detect_adapter_for_pe --length_required "$MIN_LEN" \
        2> "$o.log" \
    && mv "${o}_R1.tmp.fastq.gz" "${o}_R1.fastp.fastq.gz" \
    && mv "${o}_R2.tmp.fastq.gz" "${o}_R2.fastp.fastq.gz" \
    && echo "$s done" || { echo "$s FAIL (log: $o.log)"; return 1; }
}
export -f run_fastp

printf '%s\0' "$IN_DIR"/*_R1.fastq.gz \
    | xargs -0 -P "$JOBS" -n 1 bash -c 'run_fastp "$1"' _
echo "[$(date '+%F %T')] DONE"
