#!/bin/bash
# =============================================================================
#  02_Assembly_based / 01_assembly / MEGAHIT
#
#  샘플별 단독 조립. 빠르고 메모리를 적게 쓴다. 깊은 시료, 샘플 수가 많을 때,
#  또는 서버가 바빠 metaSPAdes 를 돌리기 어려울 때 쓴다.
#
#  같은 디렉터리의 metaspades.sh 와 **둘 중 골라서** 쓴다. 둘 다 돌려 비교하고
#  싶으면 둘 다 실행하면 된다 — 02_Quast 가 나란히 보여준다.
#    metaspades : 품질 우선. MAG binning 까지 갈 거면 보통 이쪽
#    megahit    : 속도·메모리 우선
#
#  얕은 시료에서는 MEGAHIT 의 N50 이 metaSPAdes 보다 높게 나오기도 한다
#  (커버리지가 낮으면 metaSPAdes 의 오류 교정이 불리하다). 깊이가 충분해지면
#  보통 뒤집힌다. 어느 쪽이 이 데이터에 맞는지는 02_Quast 로 직접 확인할 것.
#
#  **co-assembly 가 아니라 샘플별 조립이다** (이유는 metaspades.sh 주석 참고).
#
#  입력 : 00_Shared/04_host_removal/fastq/<SAMPLE>_clean_R{1,2}.fastq.gz
#  출력 : 01_assembly/megahit/<SAMPLE>/final.contigs.fa          원본
#         01_assembly/megahit/contigs/<SAMPLE>.contigs.fa        길이 거른 것 ← 하류 입력
#         01_assembly/megahit/assembly_stats.tsv
#
#  실행 : bash 02_Assembly_based/01_assembly/megahit.sh
#         ASM_JOBS=4 ASM_THREADS=8 bash 02_Assembly_based/01_assembly/megahit.sh
#
#  이미 끝난 샘플은 건너뛰므로, 중간에 멈췄다 다시 돌려도 된다.
# =============================================================================
set -eo pipefail
STEP_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
# config.sh 를 위로 올라가며 찾는다.
# 경로를 ../.. 처럼 세어서 지정하면 디렉터리를 한 겹 옮길 때마다 조용히 깨진다
# (이 저장소가 실제로 그 버그로 전 스크립트가 안 돌던 적이 있다).
_cfg=$STEP_DIR; while [ "$_cfg" != / ] && [ ! -f "$_cfg/config.sh" ]; do _cfg=$(dirname "$_cfg"); done
[ -f "$_cfg/config.sh" ] || { echo "ERROR: config.sh 를 찾을 수 없습니다" >&2; exit 1; }
# shellcheck disable=SC1091
source "$_cfg/config.sh"
# shellcheck disable=SC1091
source "$LIB_DIR/assembly_common.sh"

MEGAHIT=$CONDA_BASE/envs/$ENV_MEGAHIT/bin/megahit
require_path "$MEGAHIT" "megahit (conda env: $ENV_MEGAHIT)"

asm_prepare megahit
export MEGAHIT

# -----------------------------------------------------------------------------
run_one () {
    local s=$1
    local out=$OUT_ROOT/$s
    local final=$OUT_ROOT/contigs/$s.contigs.fa
    [ -s "$final" ] && { echo "$s already done"; return 0; }

    # MEGAHIT 은 출력 디렉터리가 이미 있으면 거부한다 (--continue 가 있지만 중단
    # 지점에 따라 동작이 달라진다). 여기까지 왔다는 건 컨티그가 없다는 뜻이므로
    # 실패한 찌꺼기를 치우고 처음부터 돌린다. MEGAHIT 은 빨라서 손해가 작다.
    rm -rf "$out"

    # -m 은 바이트 단위(또는 0~1 사이면 전체 메모리 대비 비율). GB 를 바이트로 바꿔 넘긴다.
    # --min-contig-len 으로 MEGAHIT 이 직접 거르게 하고, 뒤에서 이름을 붙이며 한 번 더 거른다.
    if run_nice "$MEGAHIT" \
            -1 "$IN_DIR/${s}_clean_R1.fastq.gz" \
            -2 "$IN_DIR/${s}_clean_R2.fastq.gz" \
            -o "$out" -t "$ASM_THREADS" \
            -m "$(( ASM_MEM_GB * 1024 * 1024 * 1024 ))" \
            --min-contig-len "$MIN_CONTIG" \
            > "$LOG_DIR/${s}.megahit.log" 2>&1 \
       && [ -s "$out/final.contigs.fa" ]
    then
        echo -n "$s megahit: "
        filter_contigs "$out/final.contigs.fa" "$final" "$s"
        # k-mer 단계별 중간 컨티그는 쓰지 않고 용량만 차지한다.
        rm -rf "$out/intermediate_contigs"
    else
        echo "$s FAIL (log: $LOG_DIR/${s}.megahit.log)"
        return 1
    fi
}
export -f run_one

asm_run_all
asm_versions MEGAHIT "$("$MEGAHIT" --version 2>&1 | head -1)"

log "DONE -> $OUT_ROOT"
log "다음: bash 02_Assembly_based/02_Quast/02_Quast.sh"
