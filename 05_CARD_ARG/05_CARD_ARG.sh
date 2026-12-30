#!/bin/bash
# =============================================================================
#  05  ARG — CARD protein homolog model 에 리드를 DIAMOND blastx (샘플 병렬)
#
#  조립을 거치지 않고 리드에서 바로 센다. 조립은 저빈도 ARG 를 잃기 때문에
#  내성 유전자 정량은 리드 수준이 표준이다.
#
#  입력 : 01_host_removal/fastq/<SAMPLE>_clean_R{1,2}.fastq.gz
#  출력 : 05_CARD_ARG/diamond/<SAMPLE>_R{1,2}.tsv    DIAMOND hit (outfmt 6)
#         05_CARD_ARG/diamond/<SAMPLE>.nreads        리드쌍 수 (정규화 분모)
#         05_CARD_ARG/diamond/<SAMPLE>.done          완료 표시
#         05_CARD_ARG/logs/
#
#  정량(RPKM, copies/cell)은 08_percell 에서 한다. 여기서는 hit 만 만든다.
#
#  실행 : bash 05_CARD_ARG/05_CARD_ARG.sh
#         JOBS=12 THREADS=5 bash 05_CARD_ARG/05_CARD_ARG.sh
#
#  속도 메모: DIAMOND 시간의 상당 부분이 "Loading query sequences"(gz 해제)인데
#    이건 단일 스레드다. 그래서 THREADS 를 키우는 것보다 JOBS 를 키우는 쪽이
#    전체 처리량이 좋다 (이 프로젝트에서 8x8 → 12x5 로 바꿔 효과를 봤다).
# =============================================================================
set -eo pipefail
STEP_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
# shellcheck disable=SC1091
source "$STEP_DIR/../config.sh"
# shellcheck disable=SC1091
source "$REPO/lib/diamond_reads.sh"

diamond_screen_reads "$CARD_DMND" "$STEP_DIR/diamond" "$STEP_DIR/logs" "ARG(CARD)"

{
    print_versions
    echo "# diamond : $(diamond --version 2>&1 | head -1)"
    echo "# DB      : $CARD_DMND"
    echo "# filters : --id $DMND_ID --evalue $DMND_EVALUE --max-target-seqs 1"
} > "$STEP_DIR/VERSIONS.txt"
