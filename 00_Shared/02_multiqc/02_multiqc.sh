#!/bin/bash
# =============================================================================
#  00_Shared/02_multiqc  MultiQC — 모든 도구의 로그를 한 장으로
#
#  출력 : multiqc_report.html     ← 이거 하나만 열면 된다
#         multiqc_data/           파싱된 수치 (tsv)
#
#  실행 : bash 00_Shared/02_multiqc/02_multiqc.sh
#
#  FastQC · fastp · bowtie2 · HUMAnN · QUAST 중 **그때까지 나와 있는 것**을
#  모은다. 여러 번 돌려도 되고, 돌릴 때마다 보고서를 덮어쓴다.
# =============================================================================
set -eo pipefail
STEP_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
_cfg=$STEP_DIR; while [ "$_cfg" != / ] && [ ! -f "$_cfg/config.sh" ]; do _cfg=$(dirname "$_cfg"); done
[ -f "$_cfg/config.sh" ] || { echo "ERROR: config.sh 를 찾을 수 없습니다" >&2; exit 1; }
# shellcheck disable=SC1091
source "$_cfg/config.sh"

mkdir -p "$STEP_DIR"
activate_env "$ENV_MULTIQC"

# 존재하는 입력만 넘긴다. 없는 경로를 주면 MultiQC 가 경고를 쏟는다.
# 단계 디렉터리에는 스크립트가 늘 들어 있으므로 "디렉터리가 있다"로는 부족하다.
# 안에 실제 산출물이 있는지를 본다.
SRCS=()
has_output () { [ -n "$(find "$1" -maxdepth 3 \( -name '*_fastqc.zip' -o -name '*.json' \
                        -o -name '*.log' -o -name 'report.tsv' \) -print -quit 2>/dev/null)" ]; }
for d in "$D_FASTQC" "$D_FASTP/logs" "$D_HOST/logs" "$D_HUMANN/logs" "$D_QUAST"; do
    [ -d "$d" ] && has_output "$d" && SRCS+=("$d")
done
[ "${#SRCS[@]}" -gt 0 ] || { echo "ERROR: 모을 것이 없습니다. 먼저 01_fastqc 나 03_fastp 를 돌리세요" >&2; exit 1; }

log "START — MultiQC $(multiqc --version 2>&1 | awk '{print $NF}')"
for d in "${SRCS[@]}"; do log "  입력: ${d#"$REPO"/}"; done

# --force    : 다시 돌릴 때 덮어쓴다 (안 주면 _1, _2 로 쌓인다)
# --interactive: 샘플이 많아도 그래프를 대화형으로 유지 (기본은 50개 넘으면 평면 이미지)
# --fn_as_s_name 은 쓰지 않는다 — fastqc 의 _R1/_R2 가 샘플명에 섞인다
run_nice multiqc "${SRCS[@]}" \
    --outdir "$STEP_DIR" \
    --force --interactive \
    --title "Chan_Shotgun_pipeline" \
    > "$STEP_DIR/multiqc.log" 2>&1 \
    || { echo "FAIL — $STEP_DIR/multiqc.log 확인" >&2; exit 1; }

RPT=$(ls -1 "$STEP_DIR"/*multiqc_report.html 2>/dev/null | head -1)
[ -s "$RPT" ] || { echo "ERROR: 보고서가 만들어지지 않았습니다 — $STEP_DIR/multiqc.log 확인" >&2; exit 1; }
log "DONE -> $RPT"
grep -E "Found|samples" "$STEP_DIR/multiqc.log" | tail -5 || true

# ---- 이 단계가 실제로 쓴 버전·파라미터 기록 ----
{   print_versions
    echo "# multiqc    : $(multiqc --version 2>&1 | head -1)  ($(command -v multiqc))"
    echo "# 입력 경로  : ${SRCS[*]}"
} > "$STEP_DIR/VERSIONS.txt"
