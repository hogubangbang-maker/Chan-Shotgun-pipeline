#!/bin/bash
# === 02 HUMAnN: 기능 profile (샘플 병렬) ===
# R1+R2를 합쳐 입력 (HUMAnN은 단일 파일 입력). MetaPhlAn은 HUMAnN이 내부에서 실행
# (01_metaphlan.sh 와는 독립 — taxonomy는 01, 기능은 02)
# Input:  $PROJECT/00_readQC/host_removal/<SAMPLE>_clean_R{1,2}.fastq.gz
# Output: $PROJECT/01_read_based/humann/<SAMPLE>/<SAMPLE>_{genefamilies,pathabundance,pathcoverage}.tsv

set -eo pipefail
REPO=$(cd "$(dirname "$0")/../.." && pwd)
source "$REPO/config.sh"
: "${PROJECT:?ERROR: export PROJECT=/path/to/project}"

JOBS=${JOBS:-2}              # 동시에 처리할 샘플 수 (메모리 때문에 적게)
THREADS=${THREADS:-12}       # 샘플당 thread
MIN_DISK_GB=${MIN_DISK_GB:-50}

export IN_DIR=$PROJECT/00_readQC/host_removal
export OUT_BASE=$PROJECT/01_read_based/humann
export TMP_BASE=$OUT_BASE/_combined_tmp
export HUMANN_DB_OPTS THREADS MIN_DISK_GB
mkdir -p "$OUT_BASE" "$TMP_BASE"
activate_env "$ENV_HUMANN"

# DB 경로를 config에서 지정했을 때만 옵션으로 전달 (비우면 HUMAnN 기본 DB)
HUMANN_DB_OPTS=""
[ -n "${HUMANN_NUC_DB:-}" ]  && HUMANN_DB_OPTS+=" --nucleotide-database $HUMANN_NUC_DB"
[ -n "${HUMANN_PROT_DB:-}" ] && HUMANN_DB_OPTS+=" --protein-database $HUMANN_PROT_DB"

run_humann () {
    s=$(basename "$1" _clean_R1.fastq.gz); o=$OUT_BASE/$s
    comb=$TMP_BASE/$s.fastq.gz     # 이름 기준으로 결과 파일명이 정해짐

    [ -s "$o/${s}_genefamilies.tsv" ] && [ -s "$o/${s}_pathabundance.tsv" ] \
        && [ -s "$o/${s}_pathcoverage.tsv" ] && { echo "$s already done"; return 0; }
    avail=$(df --output=avail -BG "$OUT_BASE" | tail -1 | tr -dc '0-9')
    [ "$avail" -ge "$MIN_DISK_GB" ] || { echo "$s FAIL: 디스크 여유 ${avail}GB < ${MIN_DISK_GB}GB"; return 1; }

    mkdir -p "$o"
    trap 'rm -f "$comb"' RETURN
    cat "$1" "$IN_DIR/${s}_clean_R2.fastq.gz" > "$comb" \
    && humann --input "$comb" --output "$o" --threads "$THREADS" \
        $HUMANN_DB_OPTS \
        --remove-temp-output > "$o/$s.humann.log" 2>&1 \
    && echo "$s done" || { echo "$s FAIL (log: $o/$s.humann.log)"; return 1; }
}
export -f run_humann

printf '%s\0' "$IN_DIR"/*_clean_R1.fastq.gz \
    | xargs -0 -P "$JOBS" -n 1 bash -c 'run_humann "$1"' _
echo "[$(date '+%F %T')] DONE"
