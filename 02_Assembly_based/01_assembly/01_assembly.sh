#!/bin/bash
# =============================================================================
#  02_Assembly_based/01_assembly  metaSPAdes — 샘플별 단독 조립
#
#  입력 : 04_host_removal/fastq/<SAMPLE>_clean_R{1,2}.fastq.gz
#  출력 : contigs/<SAMPLE>.contigs.fa      ← 하류 입력 (길이 거른 것)
#         spades/<SAMPLE>/                 SPAdes 원본
#         assembly_stats.tsv
#
#  실행 : bash 02_Assembly_based/01_assembly/01_assembly.sh
#         ASM_JOBS=4 ASM_THREADS=8 bash 02_Assembly_based/01_assembly/01_assembly.sh
#
#  **느리고 메모리를 많이 쓴다** — 샘플당 수 시간, 수십~수백 GB 가 흔하다.
#  ASM_JOBS x ASM_MEM_GB 가 서버 메모리를 넘지 않게 할 것 (공유 서버다).
#  중간에 멈추면 다시 실행하면 된다 — 끝난 샘플은 건너뛰고, 끊긴 샘플은 이어서 간다.
#
#  co-assembly 가 아니라 샘플별 조립이다. 합쳐 조립하면 균주가 섞여 키메라
#  컨티그가 늘어난다. scaffolds 가 아니라 contigs 만 하류로 넘긴다.
#  컨티그 이름에는 샘플명이 붙고(<샘플>_<원래이름>), MIN_CONTIG 미만은 버린다.
# =============================================================================
set -eo pipefail
STEP_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
_cfg=$STEP_DIR; while [ "$_cfg" != / ] && [ ! -f "$_cfg/config.sh" ]; do _cfg=$(dirname "$_cfg"); done
[ -f "$_cfg/config.sh" ] || { echo "ERROR: config.sh 를 찾을 수 없습니다" >&2; exit 1; }
# shellcheck disable=SC1091
source "$_cfg/config.sh"

SPADES=$CONDA_BASE/envs/$ENV_SPADES/bin/spades.py
require_path "$SPADES" "spades.py (conda env: $ENV_SPADES)"

IN_DIR=$D_HOST/fastq
require_path "$IN_DIR" "04_host_removal 출력 (먼저 00_Shared/04_host_removal 을 돌리세요)"

mapfile -t SAMPLES < <(sample_list "$IN_DIR" "_clean_R1.fastq.gz" | sort -V)
[ "${#SAMPLES[@]}" -gt 0 ] || { echo "ERROR: $IN_DIR 에 clean 리드가 없습니다" >&2; exit 1; }

RAW_ROOT=$STEP_DIR/spades        # SPAdes 가 쓰는 원본 출력
OUT_DIR=$STEP_DIR/contigs        # 길이 거른 최종 컨티그 (하류가 읽는 곳)
LOG_DIR=$STEP_DIR/logs
mkdir -p "$RAW_ROOT" "$OUT_DIR" "$LOG_DIR"

# ---- 메모리 가드 -------------------------------------------------------------
# free 의 출력은 로케일에 따라 라벨이 바뀌지만(한국어는 "메모리:")
# /proc/meminfo 는 로케일과 무관하다 — 그래서 이쪽을 읽는다.
TOTAL_MEM=$(( ASM_JOBS * ASM_MEM_GB ))
SERVER_MEM=$(awk '/^MemTotal:/{print int($2/1048576)}' /proc/meminfo)

log "START metaSPAdes — ${#SAMPLES[@]} samples"
log "  자원: ASM_JOBS=$ASM_JOBS x ASM_THREADS=$ASM_THREADS = $((ASM_JOBS*ASM_THREADS))코어 / $(nproc), nice=$NICE"
log "  메모리 상한 합계 ${TOTAL_MEM}GB / 서버 ${SERVER_MEM}GB"
[ "$TOTAL_MEM" -le "$SERVER_MEM" ] \
    || log "  *** 경고: 메모리 상한 합계가 서버 총량을 넘습니다. ASM_JOBS 를 줄이세요. ***"

export SPADES IN_DIR RAW_ROOT OUT_DIR LOG_DIR LIB_DIR
export MIN_CONTIG ASM_THREADS ASM_MEM_GB ASM_TMP NICE TASKSET CONDA_BASE

# -----------------------------------------------------------------------------
run_one () {
    local s=$1
    local out=$RAW_ROOT/$s
    local final=$OUT_DIR/$s.contigs.fa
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
        echo -n "$s: "
        python3 -I "$LIB_DIR/contig_filter.py" "$out/contigs.fasta" "$final" "$s" "$MIN_CONTIG"
        # 중간 산출물 정리 (K-mer 폴더만 샘플당 수십 GB).
        rm -rf "$out"/{K??,K???,tmp,misc,corrected} 2>/dev/null || true
        rm -f "$out"/{before_rr.fasta,first_pe_contigs.fasta} 2>/dev/null || true
        # scaffolds 와 assembly_graph 는 남긴다 (graph 기반 분석에서 다시 쓴다).
        [ -n "$tmp" ] && rm -rf "$tmp"
    else
        echo "$s FAIL (log: $LOG_DIR/${s}.metaspades.log)"
        return 1
    fi
}
export -f run_one

# 한 샘플이 실패해도 나머지는 계속 돌린다 (|| true). 몇 개가 끝났는지는
# 아래에서 컨티그 파일을 직접 세어 확인하므로, 실패가 묻히지 않는다.
printf '%s\0' "${SAMPLES[@]}" \
    | xargs -0 -P "$ASM_JOBS" -n 1 bash -c 'run_one "$1"' _ \
    | tee "$LOG_DIR/run.out" || true

python3 -I "$LIB_DIR/assembly_stats.py" "$OUT_DIR" "$STEP_DIR/assembly_stats.tsv"

NDONE=$(find "$OUT_DIR" -name '*.contigs.fa' -type f | wc -l)
log "  ${NDONE}/${#SAMPLES[@]} samples"
[ "$NDONE" -eq "${#SAMPLES[@]}" ] \
    || log "  *** $(( ${#SAMPLES[@]} - NDONE ))개 샘플이 조립되지 않았습니다. $LOG_DIR 의 로그를 확인하세요. ***"

# ---- 이 단계가 실제로 쓴 버전·파라미터 기록 ----
{   print_versions
    echo "# assembler  : metaSPAdes (--meta)"
    echo "# version    : $("$SPADES" --version 2>&1 | head -1)"
    echo "# min contig : $MIN_CONTIG bp"
    echo "# resources  : ASM_JOBS=$ASM_JOBS x ASM_THREADS=$ASM_THREADS, ${ASM_MEM_GB}GB/sample"
    echo "# 하류 입력  : $OUT_DIR  (scaffolds 아님, contigs)"
} > "$STEP_DIR/VERSIONS.txt"

log "DONE -> $OUT_DIR"
log "다음: bash 02_Assembly_based/02_Quast/02_Quast.sh"
