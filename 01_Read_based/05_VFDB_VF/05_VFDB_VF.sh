#!/bin/bash
# =============================================================================
#  01_Read_based/05_VFDB_VF  VFDB — 리드 수준 병원성 인자 (DIAMOND blastx)
#
#  입력 : 04_host_removal/fastq/<SAMPLE>_clean_R{1,2}.fastq.gz
#  출력 : diamond/<SAMPLE>_R{1,2}.tsv , <SAMPLE>.nreads
#
#  실행 : bash 01_Read_based/05_VFDB_VF/05_VFDB_VF.sh
#
#  setB(full dataset)를 쓴다 — setA(core)는 실험 검증된 핵심 VF 만 담고 있어
#  상재균의 VF 를 대부분 놓친다.
#  정량은 07_percell 이 한다.
# =============================================================================
set -eo pipefail
STEP_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
_cfg=$STEP_DIR; while [ "$_cfg" != / ] && [ ! -f "$_cfg/config.sh" ]; do _cfg=$(dirname "$_cfg"); done
[ -f "$_cfg/config.sh" ] || { echo "ERROR: config.sh 를 찾을 수 없습니다" >&2; exit 1; }
# shellcheck disable=SC1091
source "$_cfg/config.sh"
# shellcheck disable=SC1091
source "$REPO/lib/diamond_reads.sh"

diamond_screen_reads "$VFDB_DMND" "$STEP_DIR/diamond" "$STEP_DIR/logs" "VF(VFDB)"

{
    print_versions
    echo "# diamond : $(diamond --version 2>&1 | head -1)"
    echo "# DB      : $VFDB_DMND"
    echo "# faa     : $VFDB_FAA  (주석용)"
    echo "# filters : --id $DMND_ID --evalue $DMND_EVALUE --max-target-seqs 1"
} > "$STEP_DIR/VERSIONS.txt"
