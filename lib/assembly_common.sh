#!/bin/bash
# =============================================================================
#  조립 단계 공용부 — metaspades.sh 와 megahit.sh 가 source 한다.
#
#  조립기마다 명령줄은 완전히 다르지만, 그 앞뒤(샘플 목록, 메모리 가드, 컨티그
#  길이 필터, 요약표, 버전 기록)는 똑같다. 두 벌로 두면 한쪽만 고치는 일이
#  생기므로 여기 한 곳에 둔다.
#
#  쓰는 쪽에서 할 일:
#     source "$_cfg/config.sh"
#     source "$_cfg/lib/assembly_common.sh"
#     asm_prepare metaspades            # 샘플 목록·출력 폴더·자원 점검
#     run_one () { ...; }               # 샘플 하나를 조립
#     export -f run_one
#     asm_run_all                       # 병렬 실행 + 통계
#     asm_versions "spades" "$(...)"    # 버전 기록
#
#  run_one 은 xargs 아래 **별도 프로세스**에서 돈다. 거기서 읽는 변수는 전부
#  export 돼 있어야 한다 (안 그러면 빈 값으로 조용히 돌아간다 — 실제로 겪었다).
#  asm_prepare 가 공용 변수는 다 export 하지만, 조립기별 변수는 각자 export 할 것.
# =============================================================================

# -----------------------------------------------------------------------------
#  asm_prepare <도구이름>
#    SAMPLES, IN_DIR, OUT_ROOT, LOG_DIR, TOOL 을 세팅하고 자원 상황을 찍는다.
# -----------------------------------------------------------------------------
asm_prepare () {
    TOOL=$1
    [ -n "$TOOL" ] || { echo "asm_prepare: 도구 이름이 필요합니다" >&2; return 1; }
    [ -n "$STEP_DIR" ] || { echo "asm_prepare: STEP_DIR 이 없습니다" >&2; return 1; }

    IN_DIR=$D_HOST/fastq
    require_path "$IN_DIR" "04_host_removal 출력 (먼저 00_Shared/04_host_removal 을 돌리세요)" || return 1

    mapfile -t SAMPLES < <(sample_list "$IN_DIR" "_clean_R1.fastq.gz" | sort -V)
    [ "${#SAMPLES[@]}" -gt 0 ] || {
        echo "ERROR: $IN_DIR 에 clean 리드가 없습니다" >&2; return 1; }

    OUT_ROOT=$STEP_DIR/$TOOL
    LOG_DIR=$STEP_DIR/logs
    mkdir -p "$OUT_ROOT/contigs" "$LOG_DIR"

    # 메모리 가드. free 의 출력은 로케일에 따라 라벨이 바뀌지만(한국어는 "메모리:")
    # /proc/meminfo 는 로케일과 무관하다 — 그래서 이쪽을 읽는다.
    local total=$(( ASM_JOBS * ASM_MEM_GB ))
    local server
    server=$(awk '/^MemTotal:/{print int($2/1048576)}' /proc/meminfo)

    log "START [$TOOL] — ${#SAMPLES[@]} samples"
    log "  자원: ASM_JOBS=$ASM_JOBS x ASM_THREADS=$ASM_THREADS = $((ASM_JOBS*ASM_THREADS))코어 / $(nproc), nice=$NICE"
    log "  메모리 상한 합계 ${total}GB / 서버 ${server}GB"
    if [ "$total" -gt "$server" ]; then
        log "  *** 경고: 메모리 상한 합계가 서버 총량을 넘습니다. ASM_JOBS 를 줄이세요. ***"
    fi

    export TOOL IN_DIR OUT_ROOT LOG_DIR STEP_DIR LIB_DIR
    export MIN_CONTIG ASM_THREADS ASM_MEM_GB ASM_TMP NICE TASKSET CONDA_BASE
}

# -----------------------------------------------------------------------------
#  filter_contigs <입력.fa> <출력.fa> <샘플명>
#    길이 거르고 컨티그 이름에 샘플명을 붙인다. lib/contig_filter.py 가 실제 일을 한다.
# -----------------------------------------------------------------------------
filter_contigs () {
    python3 -I "$LIB_DIR/contig_filter.py" "$1" "$2" "$3" "$MIN_CONTIG"
}
export -f filter_contigs

# -----------------------------------------------------------------------------
#  asm_run_all
#    run_one 을 샘플마다 ASM_JOBS 개씩 병렬로 돌리고, 끝나면 요약표를 만든다.
# -----------------------------------------------------------------------------
asm_run_all () {
    declare -F run_one > /dev/null || {
        echo "asm_run_all: run_one 이 정의돼 있지 않습니다" >&2; return 1; }

    # 한 샘플이 실패해도 나머지는 계속 돌린다 (|| true). 몇 개가 끝났는지는
    # 아래에서 컨티그 파일을 직접 세어 확인하므로, 실패가 묻히지 않는다.
    printf '%s\0' "${SAMPLES[@]}" \
        | xargs -0 -P "$ASM_JOBS" -n 1 bash -c 'run_one "$1"' _ \
        | tee "$LOG_DIR/run_$TOOL.out" || true

    python3 -I "$LIB_DIR/assembly_stats.py" \
        "$OUT_ROOT/contigs" "$OUT_ROOT/assembly_stats.tsv"

    local ndone
    ndone=$(find "$OUT_ROOT/contigs" -name '*.contigs.fa' -type f | wc -l)
    log "  [$TOOL] ${ndone}/${#SAMPLES[@]} samples"
    if [ "$ndone" -lt "${#SAMPLES[@]}" ]; then
        log "  *** $(( ${#SAMPLES[@]} - ndone ))개 샘플이 조립되지 않았습니다. $LOG_DIR 의 로그를 확인하세요. ***"
    fi
}

# -----------------------------------------------------------------------------
#  asm_versions <이름> <버전문자열>
#    같은 디렉터리에 두 조립기가 들어오므로 파일을 도구별로 나눈다.
# -----------------------------------------------------------------------------
asm_versions () {
    {
        print_versions
        echo "# assembler  : $1"
        echo "# version    : $2"
        echo "# min contig : $MIN_CONTIG bp"
        echo "# resources  : ASM_JOBS=$ASM_JOBS x ASM_THREADS=$ASM_THREADS, ${ASM_MEM_GB}GB/sample"
    } > "$STEP_DIR/VERSIONS.$TOOL.txt"
}
