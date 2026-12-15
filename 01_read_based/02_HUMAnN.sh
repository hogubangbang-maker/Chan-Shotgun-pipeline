#!/bin/bash
# === 04 HUMAnN: 기능 profile (샘플 병렬) ===
# R1+R2를 합쳐 입력 (HUMAnN은 단일 파일 입력).
# MetaPhlAn은 다시 돌리지 않고, 01_metaphlan.sh 결과 profile을 --taxonomic-profile 로 재사용 MetaPhlAn4.1.1 아웃풋이어야함.
# (→ 01_metaphlan.sh 가 먼저 끝나 있어야 함)
# Input:  $PROJECT/00_readQC/host_removal/<SAMPLE>_clean_R{1,2}.fastq.gz
#         $PROJECT/01_read_based/metaphlan/<SAMPLE>/<SAMPLE>_profile.tsv
# Output: $PROJECT/01_read_based/humann/<SAMPLE>/<SAMPLE>_{genefamilies,pathabundance,pathcoverage}.tsv

set -eo pipefail
START=$(date +%s)            # [추가] 전체 시간 측정 시작
REPO=$(cd "$(dirname "$0")/../.." && pwd)
source "$REPO/config.sh"
: "${PROJECT:?ERROR: export PROJECT=/path/to/project}"

JOBS=${JOBS:-2}              # 동시에 처리할 샘플 수 (메모리 때문에 적게)
THREADS=${THREADS:-12}       # 샘플당 thread
MIN_DISK_GB=${MIN_DISK_GB:-50}

export IN_DIR=$PROJECT/00_readQC/host_removal
export MPA_DIR=$PROJECT/01_read_based/metaphlan      # MetaPhlAn 결과 위치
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
    mpa=$MPA_DIR/$s/${s}_profile.tsv

    [ -s "$o/${s}_genefamilies.tsv" ] && [ -s "$o/${s}_pathabundance.tsv" ] \
        && [ -s "$o/${s}_pathcoverage.tsv" ] && { echo "$s already done"; return 0; }
    [ -s "$mpa" ] || { echo "$s FAIL: MetaPhlAn profile 없음 ($mpa) → 01_metaphlan.sh 먼저 실행"; return 1; }
    avail=$(df --output=avail -BG "$OUT_BASE" | tail -1 | tr -dc '0-9')
    [ "$avail" -ge "$MIN_DISK_GB" ] || { echo "$s FAIL: 디스크 여유 ${avail}GB < ${MIN_DISK_GB}GB"; return 1; }

    mkdir -p "$o"
    trap 'rm -f "$comb"' RETURN
    t0=$(date +%s)                 # [추가] 샘플별 시작 시각
    cat "$1" "$IN_DIR/${s}_clean_R2.fastq.gz" > "$comb" \
    && humann --input "$comb" --output "$o" --threads "$THREADS" \
        --taxonomic-profile "$mpa" \
        $HUMANN_DB_OPTS \
        --remove-temp-output > "$o/$s.humann.log" 2>&1 \
    && { echo "$s done"; echo -e "$s\t$(( $(date +%s) - t0 ))\tOK" >> "$OUT_BASE/timing.tsv"; } \
    || { echo "$s FAIL (log: $o/$s.humann.log)"; echo -e "$s\t$(( $(date +%s) - t0 ))\tFAIL" >> "$OUT_BASE/timing.tsv"; return 1; }
}
export -f run_humann

printf '%s\0' "$IN_DIR"/*_clean_R1.fastq.gz \
    | xargs -0 -P "$JOBS" -n 1 bash -c 'run_humann "$1"' _
echo "[$(date '+%F %T')] DONE (total $(( ($(date +%s) - START) / 60 )) min)"   # [추가] 총 소요 시간(분)
