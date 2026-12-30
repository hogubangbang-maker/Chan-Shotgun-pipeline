#!/bin/bash
# =============================================================================
#  01_Read_based/05_VFDB_VF  VF — VFDB 에 리드를 DIAMOND blastx (샘플 병렬)
#
#  DB 는 VFDB setB (full dataset) + 돼지 병원체 보충 서열 = 30,220 서열.
#  setA(core)가 아니라 setB 를 쓰는 이유: setA 는 실험적으로 검증된 핵심 VF 만
#  담고 있어 장내 상재균의 VF 를 대부분 놓친다.
#
#  입력 : 04_host_removal/fastq/<SAMPLE>_clean_R{1,2}.fastq.gz
#  출력 : 05_VFDB_VF/diamond/<SAMPLE>_R{1,2}.tsv , <SAMPLE>.nreads , <SAMPLE>.done
#         05_VFDB_VF/logs/
#
#  정량(RPKM, copies/cell)은 07_percell 에서 한다.
#
#  실행 : bash 01_Read_based/05_VFDB_VF/05_VFDB_VF.sh
#
#  DB 를 직접 만들려면 (config.sh 의 VFDB_DMND 가 가리키는 파일):
#    wget https://www.mgc.ac.cn/VFs/Down/VFDB_setB_pro.fas.gz
#    zcat VFDB_setB_pro.fas.gz > vfdb_setB.faa          # latin-1 인코딩 주의
#    cat vfdb_setB.faa pig_extra.faa > vfdb_setB_plus_pig.faa
#    diamond makedb --in vfdb_setB_plus_pig.faa -d vfdb_setB_plus_pig
#  주석(07_percell)은 .dmnd 가 아니라 .faa 헤더를 읽으므로 둘 다 있어야 한다.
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

diamond_screen_reads "$VFDB_DMND" "$STEP_DIR/diamond" "$STEP_DIR/logs" "VF(VFDB)"

{
    print_versions
    echo "# diamond : $(diamond --version 2>&1 | head -1)"
    echo "# DB      : $VFDB_DMND"
    echo "# faa     : $VFDB_FAA  (주석용)"
    echo "# filters : --id $DMND_ID --evalue $DMND_EVALUE --max-target-seqs 1"
} > "$STEP_DIR/VERSIONS.txt"
