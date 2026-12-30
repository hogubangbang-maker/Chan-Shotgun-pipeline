#!/bin/bash
# =============================================================================
#  09  실행 요약 — 모든 단계의 샘플별 지표를 한 표로 모은다
#
#  분석이 아니라 점검이다. 군을 나누거나 검정하거나 그림을 그리지 않는다.
#  "모든 샘플이 모든 단계를 제대로 통과했는가"에만 답한다.
#
#  어느 단계든 끝난 만큼만 모은다 — 중간에 돌려도 된다.
#
#  출력 : 09_summary/pipeline_summary.tsv     샘플 x 지표
#         09_summary/step_completeness.tsv    단계별 완료/누락
#
#  실행 : bash 09_summary/09_summary.sh
#         WARN_MIN_CLASSIFIED_PCT=20 bash 09_summary/09_summary.sh
# =============================================================================
set -eo pipefail
STEP_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
# shellcheck disable=SC1091
source "$STEP_DIR/../config.sh"

require_path "$PY_PANDAS" "pandas 가 있는 python (config.sh 의 PY_PANDAS)"
mkdir -p "$D_SUMMARY"

export REPO D_SUMMARY
run_nice "$PY_PANDAS" -I "$STEP_DIR/09_summary.py" 2>&1 | tee "$D_SUMMARY/run.out"
