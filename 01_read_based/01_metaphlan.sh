#!/bin/bash
# === 01 MetaPhlAn: read-level taxonomy profile (샘플 병렬) ===
# Input:  $PROJECT/00_readQC/host_removal/<SAMPLE>_clean_R{1,2}.fastq.gz
# Output: $PROJECT/01_read_based/metaphlan/<SAMPLE>/<SAMPLE>_profile.tsv
#         (이 profile을 04_humann.sh가 재사용)

set -eo pipefail
REPO=$(cd "$(dirname "$0")/../.." && pwd)
source "$REPO/config.sh"
: "${PROJECT:?ERROR: export PROJECT=/path/to/project}"
: "${METAPHLAN_DB:?ERROR: config.sh 에서 METAPHLAN_DB 설정}"

JOBS=${JOBS:-6}            # 동시에 처리할 샘플 수
THREADS=${THREADS:-8}      # 샘플당 thread

export IN_DIR=$PROJECT/00_readQC/host_removal
export OUT_BASE=$PROJECT/01_read_based/metaphlan
export METAPHLAN_DB METAPHLAN_INDEX THREADS
mkdir -p "$OUT_BASE"
activate_env "$ENV_METAPHLAN"

run_metaphlan () {
    s=$(basename "$1" _clean_R1.fastq.gz); o=$OUT_BASE/$s
    [ -s "$o/${s}_profile.tsv" ] && { echo "$s already done"; return 0; }
    mkdir -p "$o"
    metaphlan "$1,$IN_DIR/${s}_clean_R2.fastq.gz" --input_type fastq \
        --nproc "$THREADS" --bowtie2db "$METAPHLAN_DB" --index "$METAPHLAN_INDEX" \
        -o "$o/${s}_profile.tmp" > "$o/$s.log" 2>&1 \
    && mv "$o/${s}_profile.tmp" "$o/${s}_profile.tsv" \
    && echo "$s done" || { echo "$s FAIL (log: $o/$s.log)"; return 1; }
}
export -f run_metaphlan

printf '%s\0' "$IN_DIR"/*_clean_R1.fastq.gz \
    | xargs -0 -P "$JOBS" -n 1 bash -c 'run_metaphlan "$1"' _
echo "[$(date '+%F %T')] DONE"
