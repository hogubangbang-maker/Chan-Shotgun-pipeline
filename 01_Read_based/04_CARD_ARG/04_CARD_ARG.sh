#!/bin/bash
# =============================================================================
#  01_Read_based/04_CARD_ARG  ARG — CARD protein homolog model 에 리드를 DIAMOND blastx (샘플 병렬)
#
#  조립을 거치지 않고 리드에서 바로 센다. 조립은 저빈도 ARG 를 잃기 때문에
#  내성 유전자 정량은 리드 수준이 표준이다.
#
#  입력 : 04_host_removal/fastq/<SAMPLE>_clean_R{1,2}.fastq.gz
#  출력 : 04_CARD_ARG/diamond/<SAMPLE>_R{1,2}.tsv    DIAMOND hit (outfmt 6)
#         04_CARD_ARG/diamond/<SAMPLE>.nreads        리드쌍 수 (정규화 분모)
#         04_CARD_ARG/diamond/<SAMPLE>.done          완료 표시
#         04_CARD_ARG/logs/
#
#  정량(RPKM, copies/cell)은 07_percell 에서 한다. 여기서는 hit 만 만든다.
#
#  실행 : bash 01_Read_based/04_CARD_ARG/04_CARD_ARG.sh
#         JOBS=12 THREADS=5 bash 01_Read_based/04_CARD_ARG/04_CARD_ARG.sh
#
#  속도 메모: DIAMOND 시간의 상당 부분이 "Loading query sequences"(gz 해제)인데
#    이건 단일 스레드다. 그래서 THREADS 를 키우는 것보다 JOBS 를 키우는 쪽이
#    전체 처리량이 좋다 (이 프로젝트에서 8x8 → 12x5 로 바꿔 효과를 봤다).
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
# shellcheck disable=SC1091
source "$REPO/lib/diamond_reads.sh"

diamond_screen_reads "$CARD_DMND" "$STEP_DIR/diamond" "$STEP_DIR/logs" "ARG(CARD)"

{
    print_versions
    echo "# diamond : $(diamond --version 2>&1 | head -1)"
    echo "# DB      : $CARD_DMND"
    echo "# filters : --id $DMND_ID --evalue $DMND_EVALUE --max-target-seqs 1"
} > "$STEP_DIR/VERSIONS.txt"
