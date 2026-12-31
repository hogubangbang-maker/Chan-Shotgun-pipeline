#!/bin/bash
# =============================================================================
#  01_Read_based/07_percell  ARG·VF 정량 — RPKM 과 copies/cell
#
#  입력 : 04_CARD_ARG/diamond/ , 05_VFDB_VF/diamond/
#         06_microbecensus/microbecensus_summary.tsv   (copies/cell 에만 필요)
#  출력 : tables/percell_{arg_aro,arg_class,vf_gene,vf_category}.tsv
#         tables/rpkm_*.tsv
#         tables/sample_summary.tsv      샘플 하나 = 한 행
#
#  실행 : bash 01_Read_based/07_percell/07_percell.sh
#
#  06_microbecensus 가 없으면 RPKM 만 내고 copies/cell 은 건너뛴다.
#  hit 선별은 두 단위가 같다 — 정렬 ≥ MIN_AA aa, 리드당 bitscore 최고 1개,
#  EXCLUDE_ARO 제외.
# =============================================================================
set -eo pipefail
STEP_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
_cfg=$STEP_DIR; while [ "$_cfg" != / ] && [ ! -f "$_cfg/config.sh" ]; do _cfg=$(dirname "$_cfg"); done
[ -f "$_cfg/config.sh" ] || { echo "ERROR: config.sh 를 찾을 수 없습니다" >&2; exit 1; }
# shellcheck disable=SC1091
source "$_cfg/config.sh"

OUT_TABLES=$STEP_DIR/tables
LOG_DIR=$STEP_DIR/logs
mkdir -p "$OUT_TABLES" "$LOG_DIR"

require_path "$PY_PANDAS"       "pandas 가 있는 python (config.sh 의 PY_PANDAS)"
require_path "$CARD_ARO_INDEX"  "CARD aro_index.tsv"
require_path "$VFDB_FAA"        "VFDB .faa (VF 주석용)"

# 집계는 CPU 를 짧고 굵게 쓴다. 공유 서버이므로 프로세스 수를 JOBS 에 맞춘다.
export D_ARG D_VF D_MC OUT_TABLES CARD_ARO_INDEX VFDB_FAA MIN_AA EXCLUDE_ARO
export AGG_PROC=${AGG_PROC:-$JOBS}

log "START — MIN_AA=$MIN_AA, 프로세스 $AGG_PROC, nice=$NICE"
log "제외 ARO: ${EXCLUDE_ARO:-(없음)}"
PY_SCRIPT=$STEP_DIR/$(basename "${BASH_SOURCE[0]}" .sh).py
require_path "$PY_SCRIPT" "집계 스크립트"
run_nice "$PY_PANDAS" -I "$PY_SCRIPT" 2>&1 | tee "$LOG_DIR/run.out"
log "DONE -> $OUT_TABLES"

# ---- 이 단계가 실제로 쓴 버전·파라미터 기록 ----
{   print_versions
    echo "# python     : $PY_PANDAS"
    echo "# 최소 정렬  : MIN_AA=$MIN_AA aa"
    echo "# 제외 ARO   : ${EXCLUDE_ARO:-(없음)}"
    echo "# hit 선별   : 리드당 bitscore 최고 1개"
    echo "# 단위       : RPKM (04·05 만 있으면) + copies/cell (06 의 GE 필요)"
} > "$STEP_DIR/VERSIONS.txt"
