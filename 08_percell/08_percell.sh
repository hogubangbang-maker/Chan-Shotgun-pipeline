#!/bin/bash
# =============================================================================
#  08  ARG·VF 정량 — RPKM + 세포당 카피 수 (08_percell.py 실행기)
#
#  RPKM 은 05·06 만 끝나면 바로 나온다 (스크리닝용).
#  copies/cell 은 07_microbecensus 까지 끝나야 나온다 (보고용 주 단위).
#  07 이 아직이면 RPKM 만 쓰고 넘어간다 — 에러가 아니다.
#
#  입력 : 05_CARD_ARG/diamond/ , 06_VFDB_VF/diamond/ , 07_microbecensus/
#  출력 : 08_percell/tables/*.tsv
#
#  실행 : bash 08_percell/08_percell.sh
# =============================================================================
set -eo pipefail
STEP_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
# shellcheck disable=SC1091
source "$STEP_DIR/../config.sh"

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
run_nice "$PY_PANDAS" -I "$STEP_DIR/08_percell.py" 2>&1 | tee "$LOG_DIR/run.out"
log "DONE -> $OUT_TABLES"
