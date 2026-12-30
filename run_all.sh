#!/bin/bash
# =============================================================================
#  전체 실행기 — 00 부터 09 까지 차례로 돌린다
#
#  각 단계는 이미 끝난 샘플을 건너뛰므로, 중간에 멈췄다 다시 돌려도 된다.
#  한 단계가 실패하면 거기서 멈춘다 (다음 단계가 반쪽 입력을 먹지 않게).
#
#  실행 :
#    bash run_all.sh                 # 전부
#    bash run_all.sh 05 06 08        # 지정한 단계만
#    nohup bash run_all.sh > run_all.out 2>&1 &     # 오래 걸리므로 보통 이렇게
#
#  시작 전에 반드시:
#    1. config.sh 의 READS_DIR 이 원시 fastq 를 가리키는지 확인
#       (또는  ln -s /path/to/fastq input/reads)
#    2. config.sh 의 R1_SUF / R2_SUF 가 실제 파일명과 맞는지 확인
#    3. JOBS x THREADS 가 쓰려는 코어 수인지 확인 — 공유 서버다
# =============================================================================
set -eo pipefail
REPO=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
# shellcheck disable=SC1091
source "$REPO/config.sh"

declare -A STEPS=(
    [00]=00_fastp/00_fastp.sh
    [01]=01_host_removal/01_host_removal.sh
    [02]=02_metaphlan/02_metaphlan.sh
    [03]=03_humann/03_humann.sh
    [04]=04_merge/04_merge.sh
    [05]=05_CARD_ARG/05_CARD_ARG.sh
    [06]=06_VFDB_VF/06_VFDB_VF.sh
    [07]=07_microbecensus/07_microbecensus.sh
    [08]=08_percell/08_percell.sh
    [09]=09_summary/09_summary.sh
)
ORDER=(00 01 02 03 04 05 06 07 08 09)

WANT=("$@")
[ "${#WANT[@]}" -eq 0 ] && WANT=("${ORDER[@]}")

mkdir -p "$REPO/logs"
MASTER=$REPO/logs/run_all_$(date '+%Y%m%d_%H%M%S').log
: > "$MASTER"

echo "=============================================================="  | tee -a "$MASTER"
echo " Chan_Shotgun_pipeline"                                          | tee -a "$MASTER"
echo " 저장소 : $REPO"                                                  | tee -a "$MASTER"
echo " 리드   : $READS_DIR  (${R1_SUF} / ${R2_SUF})"                    | tee -a "$MASTER"
echo " 코어   : JOBS=$JOBS x THREADS=$THREADS = $((JOBS*THREADS)) / $(nproc)  (nice $NICE)" | tee -a "$MASTER"
echo " 단계   : ${WANT[*]}"                                             | tee -a "$MASTER"
echo "=============================================================="  | tee -a "$MASTER"

for k in "${WANT[@]}"; do
    s=${STEPS[$k]:-}
    [ -n "$s" ] || { echo "알 수 없는 단계: $k (가능: ${ORDER[*]})" | tee -a "$MASTER"; exit 1; }
    t0=$(date +%s)
    echo | tee -a "$MASTER"
    echo "---- [$k] $s  시작 $(date '+%F %T') ----" | tee -a "$MASTER"
    if bash "$REPO/$s" 2>&1 | tee -a "$MASTER"; then
        echo "---- [$k] 완료 ($(( ($(date +%s) - t0) / 60 ))분) ----" | tee -a "$MASTER"
    else
        echo "---- [$k] 실패. 여기서 멈춥니다. 로그: $MASTER ----" | tee -a "$MASTER"
        exit 1
    fi
done

echo | tee -a "$MASTER"
echo "전체 완료. 로그: $MASTER" | tee -a "$MASTER"
