#!/bin/bash
# =============================================================================
#  00_Shared/99_summary  실행 요약 — 모든 단계의 샘플별 지표를 한 표로 모은다
#
#  분석이 아니라 점검이다. 군을 나누거나 검정하거나 그림을 그리지 않는다.
#  "모든 샘플이 모든 단계를 제대로 통과했는가"에만 답한다.
#
#  어느 단계든 끝난 만큼만 모은다 — 중간에 돌려도 된다.
#
#  출력 : 99_summary/pipeline_summary.tsv     샘플 x 지표
#         99_summary/step_completeness.tsv    단계별 완료/누락
#
#  실행 : bash 00_Shared/99_summary/99_summary.sh
#         WARN_MIN_CLASSIFIED_PCT=20 bash 00_Shared/99_summary/99_summary.sh
# =============================================================================
set -eo pipefail
STEP_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
# config.sh 를 위로 올라가며 찾는다.
# 경로를 ../.. 처럼 세어서 지정하면 디렉터리를 한 겹 옮길 때마다 조용히 깨진다
# (이 저장소가 실제로 그 버그로 전 스크립트가 안 돌던 적이 있다).
_cfg=$STEP_DIR; while [ "$_cfg" != / ] && [ ! -f "$_cfg/config.sh" ]; do _cfg=$(dirname "$_cfg"); done
[ -f "$_cfg/config.sh" ] || { echo "ERROR: config.sh 를 찾을 수 없습니다 ($STEP_DIR=$$STEP_DIR)" >&2; exit 1; }
# shellcheck disable=SC1091
source "$_cfg/config.sh"

require_path "$PY_PANDAS" "pandas 가 있는 python (config.sh 의 PY_PANDAS)"
mkdir -p "$D_SUMMARY"

export REPO D_SUMMARY
# 파이썬 쪽 파일명은 이 스크립트 이름에서 끌어온다. 경로에 이름을 박아 두면
# 단계 이름을 바꿀 때 한쪽만 바뀌어 조용히 깨진다 (실제로 그래서 깨져 있었다).
PY_SCRIPT=$STEP_DIR/$(basename "${BASH_SOURCE[0]}" .sh).py
require_path "$PY_SCRIPT" "집계 스크립트"
run_nice "$PY_PANDAS" -I "$PY_SCRIPT" 2>&1 | tee "$D_SUMMARY/run.out"

# ---- 이 단계가 실제로 쓴 버전·파라미터 기록 ----
{   print_versions
    echo "# python     : $PY_PANDAS"
    echo "# 이 단계는 집계만 한다 — 자동으로 제외하는 샘플은 없다."
} > "$STEP_DIR/VERSIONS.txt"
