#!/bin/bash
# =============================================================================
#  00_Shared/99_summary  실행 점검표
#
#  출력 : pipeline_summary.tsv      샘플 x 지표
#         step_completeness.tsv     단계별 완료/누락
#
#  실행 : bash 00_Shared/99_summary/99_summary.sh
#         WARN_MIN_CLASSIFIED_PCT=20 bash 00_Shared/99_summary/99_summary.sh
#
#  "모든 샘플이 모든 단계를 통과했는가"만 본다. 군을 나누거나 검정하지 않고,
#  기준에 걸리는 샘플을 알려줄 뿐 자동으로 제외하지 않는다.
#  어느 단계든 끝난 만큼만 모으므로 중간에 돌려도 된다.
# =============================================================================
set -eo pipefail
STEP_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
_cfg=$STEP_DIR; while [ "$_cfg" != / ] && [ ! -f "$_cfg/config.sh" ]; do _cfg=$(dirname "$_cfg"); done
[ -f "$_cfg/config.sh" ] || { echo "ERROR: config.sh 를 찾을 수 없습니다" >&2; exit 1; }
# shellcheck disable=SC1091
source "$_cfg/config.sh"

require_path "$PY_PANDAS" "pandas 가 있는 python (config.sh 의 PY_PANDAS)"
mkdir -p "$D_SUMMARY"

export REPO D_SUMMARY
PY_SCRIPT=$STEP_DIR/$(basename "${BASH_SOURCE[0]}" .sh).py
require_path "$PY_SCRIPT" "집계 스크립트"
run_nice "$PY_PANDAS" -I "$PY_SCRIPT" 2>&1 | tee "$D_SUMMARY/run.out"

# ---- 이 단계가 실제로 쓴 버전·파라미터 기록 ----
{   print_versions
    echo "# python     : $PY_PANDAS"
    echo "# 이 단계는 집계만 한다 — 자동으로 제외하는 샘플은 없다."
} > "$STEP_DIR/VERSIONS.txt"
