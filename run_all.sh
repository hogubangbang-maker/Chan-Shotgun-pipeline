#!/bin/bash
# =============================================================================
#  전체 실행기
#
#  각 단계는 이미 끝난 샘플을 건너뛰므로, 중간에 멈췄다 다시 돌려도 된다.
#  한 단계가 실패하면 거기서 멈춘다 (다음 단계가 반쪽 입력을 먹지 않게).
#
#  실행 :
#    bash run_all.sh                    # 공용 + 리드 기반 (조립은 안 함 — 아래 참고)
#    bash run_all.sh shared             # 00_Shared 만 (QC·전처리)
#    bash run_all.sh read               # 01_Read_based 만
#    bash run_all.sh asm                # 02_Assembly_based 만
#    bash run_all.sh all                # 전부
#    bash run_all.sh metaphlan humann   # 지정한 단계만
#    bash run_all.sh list               # 단계 이름 목록
#    nohup bash run_all.sh > run_all.out 2>&1 &    # 오래 걸리므로 보통 이렇게
#
#  **단계는 번호가 아니라 이름으로 고른다.** 갈래마다 01 부터 다시 번호를 매기므로
#  (00_Shared/01_fastqc 와 01_Read_based/01_metaphlan 이 둘 다 "01") 번호로는
#  가리킬 수가 없다. 이름은 안 겹치고, 디렉터리를 재배치해도 안 바뀐다.
#
#  **조립은 기본에 넣지 않았다.** metaSPAdes 는 샘플당 수 시간에 수십~수백 GB 를
#  쓴다. 공유 서버에서 `bash run_all.sh` 한 줄이 그걸 조용히 띄우면 안 되므로,
#  조립은 `asm` 이나 `all`, 또는 이름으로 명시해야 돌아간다. 돌리기 전에 config.sh 의
#  ASSEMBLER / ASM_JOBS / ASM_MEM_GB 를 반드시 확인할 것.
#
#  시작 전에 반드시:
#    1. config.sh 의 READS_DIR 이 원시 fastq 를 가리키는지 확인
#       (또는  ln -s /path/to/fastq input/reads)
#    2. config.sh 의 R1_SUF / R2_SUF 가 실제 파일명과 맞는지 확인
#    3. JOBS x THREADS 가 쓰려는 코어 수인지 확인 — 공유 서버다
#    4. bash setup/setup_databases.sh check  로 DB 가 다 있는지 확인
# =============================================================================
set -eo pipefail
REPO=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
# shellcheck disable=SC1091
source "$REPO/config.sh"

# ---- 단계 이름 → 스크립트 경로 ----------------------------------------------
# 경로는 config.sh 의 D_* 를 쓴다. 디렉터리를 옮기면 config.sh 만 고치면 된다.
declare -A STEPS=(
    [fastqc]=$D_FASTQC/01_fastqc.sh
    [multiqc]=$D_MULTIQC/02_multiqc.sh
    [fastp]=$D_FASTP/03_fastp.sh
    [host_removal]=$D_HOST/04_host_removal.sh
    [summary]=$D_SUMMARY/99_summary.sh

    [metaphlan]=$D_MPA/01_metaphlan.sh
    [humann]=$D_HUMANN/02_humann.sh
    [merge]=$D_MERGE/03_merge.sh
    [card]=$D_ARG/04_CARD_ARG.sh
    [vfdb]=$D_VF/05_VFDB_VF.sh
    [microbecensus]=$D_MC/06_microbecensus.sh
    [percell]=$D_PERCELL/07_percell.sh

    [metaspades]=$D_ASM/metaspades.sh
    [megahit]=$D_ASM/megahit.sh
    [quast]=$D_QUAST/02_Quast.sh
)

# ---- 실행 순서 ---------------------------------------------------------------
# fastqc 와 multiqc 는 일부러 전처리 **뒤에** 한 번 더 돈다. fastqc 는 그 시점에
# 있는 리드를 전부 보므로, 처음에는 raw 만, 두 번째에는 trimmed·clean 까지 채운다.
# 이미 만든 보고서는 건너뛰므로 낭비가 없다. 그래야 MultiQC 한 장에
# raw → trimmed → clean 이 다 들어간다.
SHARED_ORDER=(fastqc fastp host_removal fastqc multiqc)
READ_ORDER=(metaphlan humann merge card vfdb microbecensus percell summary)

# 조립기는 config.sh 의 ASSEMBLER 가 고른다 (직접 이름으로 부르면 그게 우선).
case "$ASSEMBLER" in
    metaspades) ASM_TOOLS=(metaspades) ;;
    megahit)    ASM_TOOLS=(megahit) ;;
    both)       ASM_TOOLS=(metaspades megahit) ;;
    *) echo "ERROR: ASSEMBLER='$ASSEMBLER' (metaspades|megahit|both 중 하나)" >&2; exit 1 ;;
esac
ASM_ORDER=("${ASM_TOOLS[@]}" quast)

case "${1:-}" in
    "")       WANT=("${SHARED_ORDER[@]}" "${READ_ORDER[@]}") ;;
    shared)   WANT=("${SHARED_ORDER[@]}") ;;
    read)     WANT=("${READ_ORDER[@]}") ;;
    asm)      WANT=("${ASM_ORDER[@]}") ;;
    all)      WANT=("${SHARED_ORDER[@]}" "${READ_ORDER[@]}" "${ASM_ORDER[@]}") ;;
    list)
        echo "00_Shared         : ${SHARED_ORDER[*]}"
        echo "01_Read_based     : ${READ_ORDER[*]}"
        echo "02_Assembly_based : metaspades megahit quast"
        exit 0 ;;
    *)        WANT=("$@") ;;
esac

# 알 수 없는 이름은 **돌리기 전에** 다 걸러낸다. 10번째 단계에서 오타로 멈추면
# 앞의 몇 시간이 아깝다.
BAD=()
for k in "${WANT[@]}"; do [ -n "${STEPS[$k]:-}" ] || BAD+=("$k"); done
[ "${#BAD[@]}" -eq 0 ] || {
    echo "ERROR: 알 수 없는 단계: ${BAD[*]}" >&2
    echo "       가능한 이름: $(echo "${!STEPS[@]}" | tr ' ' '\n' | sort | tr '\n' ' ')" >&2
    exit 1; }
for k in "${WANT[@]}"; do
    require_path "${STEPS[$k]}" "단계 스크립트 ($k)" || exit 1
done

mkdir -p "$REPO/logs"
MASTER=$REPO/logs/run_all_$(date '+%Y%m%d_%H%M%S').log
: > "$MASTER"

{
echo "=============================================================="
echo " Chan_Shotgun_pipeline"
echo " 저장소 : $REPO"
echo " 리드   : $READS_DIR  (${R1_SUF} / ${R2_SUF})"
echo " 코어   : JOBS=$JOBS x THREADS=$THREADS = $((JOBS*THREADS)) / $(nproc)  (nice $NICE)"
echo " 숙주   : ${HOST_BT2_IDX:-(없음 — host_removal 을 건너뜁니다)}"
echo " 단계   : ${WANT[*]}"
for k in "${WANT[@]}"; do
    case $k in metaspades|megahit)
        echo " 조립   : ASM_JOBS=$ASM_JOBS x ASM_THREADS=$ASM_THREADS, 메모리 상한 $((ASM_JOBS*ASM_MEM_GB))GB, 최소 컨티그 ${MIN_CONTIG}bp"
        break ;;
    esac
done
echo "=============================================================="
} | tee -a "$MASTER"

for k in "${WANT[@]}"; do
    s=${STEPS[$k]}
    t0=$(date +%s)
    echo | tee -a "$MASTER"
    echo "---- [$k] ${s#"$REPO"/}  시작 $(date '+%F %T') ----" | tee -a "$MASTER"
    if bash "$s" 2>&1 | tee -a "$MASTER"; then
        echo "---- [$k] 완료 ($(( ($(date +%s) - t0) / 60 ))분) ----" | tee -a "$MASTER"
    else
        echo "---- [$k] 실패. 여기서 멈춥니다. 로그: $MASTER ----" | tee -a "$MASTER"
        exit 1
    fi
done

echo | tee -a "$MASTER"
echo "전체 완료. 로그: $MASTER" | tee -a "$MASTER"
