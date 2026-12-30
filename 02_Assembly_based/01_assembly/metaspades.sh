#!/bin/bash
# =============================================================================
#  02_Assembly_based / 01_assembly / metaSPAdes
#
#  샘플별 단독 조립. 정확도·컨티그 연속성이 높은 대신 느리고 메모리를 많이 쓴다
#  (샘플당 수 시간, 수십~수백 GB 가 흔하다).
#
#  같은 디렉터리의 megahit.sh 와 **둘 중 골라서** 쓴다. 둘 다 돌려 비교하고
#  싶으면 둘 다 실행하면 된다 — 02_Quast 가 나란히 보여준다.
#    metaspades : 품질 우선. MAG binning 까지 갈 거면 보통 이쪽
#    megahit    : 속도·메모리 우선. 깊은 시료나 서버가 바쁠 때
#
#  **co-assembly 가 아니라 샘플별 조립이다.** 여러 샘플을 합쳐 조립하면 균주가
#  섞여 키메라 컨티그가 늘어난다. 샘플별로 조립하고 필요하면 나중에 묶는 쪽이
#  일반적으로 안전하다.
#
#  **scaffolds 가 아니라 contigs 를 쓴다.** scaffold 는 N 으로 이어붙인 추정이라
#  유전자 예측·binning 에서 가짜 접합을 만든다. metaSPAdes 는 둘 다 내놓지만
#  이 프로토콜은 contigs.fasta 만 하류로 넘긴다.
#
#  입력 : 00_Shared/04_host_removal/fastq/<SAMPLE>_clean_R{1,2}.fastq.gz
#  출력 : 01_assembly/metaspades/<SAMPLE>/contigs.fasta          원본
#         01_assembly/metaspades/contigs/<SAMPLE>.contigs.fa     길이 거른 것 ← 하류 입력
#         01_assembly/metaspades/assembly_stats.tsv
#
#  실행 : bash 02_Assembly_based/01_assembly/metaspades.sh
#         ASM_JOBS=4 ASM_THREADS=8 bash 02_Assembly_based/01_assembly/metaspades.sh
#
#  자원 메모: ASM_JOBS x ASM_MEM_GB 가 서버 메모리를 넘지 않게 할 것. 공유 서버다.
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

SPADES=$CONDA_BASE/envs/$ENV_SPADES/bin/spades.py
require_path "$SPADES" "spades.py (conda env: $ENV_SPADES)"

asm_prepare metaspades
export SPADES

# -----------------------------------------------------------------------------
run_one () {
    local s=$1
    local out=$OUT_ROOT/$s
    local final=$OUT_ROOT/contigs/$s.contigs.fa
    [ -s "$final" ] && { echo "$s already done"; return 0; }

    mkdir -p "$out"
    local tmp=${ASM_TMP:+$ASM_TMP/$s}
    [ -n "$tmp" ] && mkdir -p "$tmp"

    # --meta 가 metaSPAdes 다.
    # --only-assembler 는 쓰지 않는다 — 오류 교정이 메타게놈 조립 품질에 크게 기여한다.
    # -m 은 GB 단위 상한. 넘으면 SPAdes 가 스스로 멈춘다 (OOM 으로 서버를 죽이지 않게).
    local args=(--meta
                -1 "$IN_DIR/${s}_clean_R1.fastq.gz"
                -2 "$IN_DIR/${s}_clean_R2.fastq.gz"
                -o "$out" -t "$ASM_THREADS" -m "$ASM_MEM_GB")
    [ -n "$tmp" ] && args+=(--tmp-dir "$tmp")

    # SPAdes 는 자체 이어하기를 지원한다. params.txt 는 있는데 contigs.fasta 가
    # 없으면 중간에 끊긴 것이므로 --continue 로 이어붙인다 (처음부터 다시 돌리면
    # 몇 시간을 버린다). --continue 는 다른 인자를 받지 않는다.
    if [ -f "$out/params.txt" ] && [ ! -s "$out/contigs.fasta" ]; then
        echo "$s 이어서 진행 (--continue)"
        args=(--continue -o "$out")
    fi

    if run_nice "$SPADES" "${args[@]}" > "$LOG_DIR/${s}.metaspades.log" 2>&1 \
       && [ -s "$out/contigs.fasta" ]
    then
        echo -n "$s metaspades: "
        filter_contigs "$out/contigs.fasta" "$final" "$s"
        # 중간 산출물은 매우 크다 (K-mer 폴더가 샘플당 수십 GB). 컨티그를 확보했으면 지운다.
        rm -rf "$out"/{K??,K???,tmp,misc,corrected} 2>/dev/null || true
        # before_rr / first_pe_contigs 는 조립 과정의 중간 FASTA 다. 하류에서 아무도
        # 읽지 않고, 합쳐서 contigs.fasta 의 2~3배가 된다 (샘플당 수백 MB~GB).
        rm -f "$out"/{before_rr.fasta,first_pe_contigs.fasta} 2>/dev/null || true
        # **scaffolds 와 assembly_graph 는 남긴다.** 이 파이프라인은 쓰지 않지만,
        # 용량이 contigs 와 비슷한 수준이고 graph 기반 분석(plasmid·virus 의 원형
        # 판정, 균주 분리)에서 다시 필요해지는 일이 실제로 있다. 지우면 조립을
        # 통째로 다시 돌려야 하므로 그 비용이 디스크값보다 크다.
        [ -n "$tmp" ] && rm -rf "$tmp"
    else
        echo "$s FAIL (log: $LOG_DIR/${s}.metaspades.log)"
        return 1
    fi
}
export -f run_one

asm_run_all
asm_versions metaSPAdes "$("$SPADES" --version 2>&1 | head -1)"

log "DONE -> $OUT_ROOT"
log "다음: bash 02_Assembly_based/02_Quast/02_Quast.sh"
