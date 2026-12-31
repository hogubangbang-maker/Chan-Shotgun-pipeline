#!/bin/bash
# =============================================================================
#  01_Read_based/04_CARD_ARG  CARD — 리드 수준 항생제 내성 유전자 (DIAMOND blastx)
#
#  입력 : 04_host_removal/fastq/<SAMPLE>_clean_R{1,2}.fastq.gz
#  출력 : diamond/<SAMPLE>_R{1,2}.tsv , <SAMPLE>.nreads
#
#  실행 : bash 01_Read_based/04_CARD_ARG/04_CARD_ARG.sh
#         JOBS=12 THREADS=5 bash 01_Read_based/04_CARD_ARG/04_CARD_ARG.sh
#
#  정량은 07_percell 이 한다 (RPKM 과 copies/cell).
#  필터는 config.sh 의 DMND_ID / DMND_EVALUE / DMND_BLOCK 으로 정한다.
# =============================================================================
set -eo pipefail
STEP_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
_cfg=$STEP_DIR; while [ "$_cfg" != / ] && [ ! -f "$_cfg/config.sh" ]; do _cfg=$(dirname "$_cfg"); done
[ -f "$_cfg/config.sh" ] || { echo "ERROR: config.sh 를 찾을 수 없습니다" >&2; exit 1; }
# shellcheck disable=SC1091
source "$_cfg/config.sh"
# shellcheck disable=SC1091
source "$REPO/lib/diamond_reads.sh"

diamond_screen_reads "$CARD_DMND" "$STEP_DIR/diamond" "$STEP_DIR/logs" "ARG(CARD)"

{
    print_versions
    echo "# diamond : $(diamond --version 2>&1 | head -1)"
    echo "# DB      : $CARD_DMND"
    echo "# filters : --id $DMND_ID --evalue $DMND_EVALUE --max-target-seqs 1"
} > "$STEP_DIR/VERSIONS.txt"
