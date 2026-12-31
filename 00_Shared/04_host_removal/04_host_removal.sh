#!/bin/bash
# =============================================================================
#  00_Shared/04_host_removal  Host removal — 숙주 유래 리드 제거 (샘플 병렬)
#
#  두 mate 가 모두 숙주에 붙지 않은 pair 만 남긴다 (samtools -f 12).
#  한쪽만 붙은 pair 는 버린다 — 숙주 유래일 가능성이 높고, 남기면 짝이 깨져
#  하위 도구가 틀어진다.
#
#  숙주 유전체는 config.sh 의 HOST_BT2_IDX 로 정한다.
#  **비어 있으면 이 단계를 건너뛴다** — 환경 시료처럼 숙주가 없는 데이터용.
#  그때는 03_fastp 결과를 다음 단계가 기대하는 이름으로 링크만 걸어 넘긴다.
#
#  입력 : 03_fastp/fastq/<SAMPLE>_R{1,2}.fastp.fastq.gz
#  출력 : 04_host_removal/fastq/<SAMPLE>_clean_R{1,2}.fastq.gz
#         04_host_removal/logs/<SAMPLE>.bowtie2.log
#         04_host_removal/host_removal_summary.tsv
#
#  실행 : bash 00_Shared/04_host_removal/04_host_removal.sh
#         HOST_BT2_IDX=$DB_ROOT/Bowtie2_indexes/Human/GRCh38_noalt_decoy_as \
#           bash 00_Shared/04_host_removal/04_host_removal.sh
#
#  숙주 index 가 없으면 만든다:
#    bash setup/setup_databases.sh host /path/to/genome.fa 이름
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

IN_DIR=$D_FASTP/fastq
require_path "$IN_DIR" "03_fastp 출력 (먼저 03_fastp/03_fastp.sh 를 돌리세요)"

OUT_DIR=$STEP_DIR/fastq
LOG_DIR=$STEP_DIR/logs
mkdir -p "$OUT_DIR" "$LOG_DIR"

mapfile -t SAMPLES < <(sample_list "$IN_DIR" "_R1.fastp.fastq.gz" | sort -V)
[ "${#SAMPLES[@]}" -gt 0 ] || { echo "ERROR: $IN_DIR 에 트리밍된 리드가 없습니다" >&2; exit 1; }

# =============================================================================
#  숙주 유전체가 지정되지 않은 경우 — 건너뛰기
# =============================================================================
if [ -z "${HOST_BT2_IDX:-}" ]; then
    log "HOST_BT2_IDX 가 비어 있어 숙주 제거를 건너뜁니다 (환경 시료 등)"
    log "숙주를 제거하려면 config.sh 에서 HOST_BT2_IDX 를 지정하세요"
    for s in "${SAMPLES[@]}"; do
        for r in 1 2; do
            src=$IN_DIR/${s}_R${r}.fastp.fastq.gz
            dst=$OUT_DIR/${s}_clean_R${r}.fastq.gz
            [ -e "$dst" ] || ln -s "$src" "$dst"
        done
    done
    {
        printf 'sample\tpairs_in\thost_aln_rate_pct\tpairs_kept\tkept_pct\n'
        for s in "${SAMPLES[@]}"; do
            n=$(zcat "$IN_DIR/${s}_R1.fastp.fastq.gz" | awk 'END{print int(NR/4)}')
            printf '%s\t%s\tNA\t%s\t100.00\n' "$s" "$n" "$n"
        done
    } > "$STEP_DIR/host_removal_summary.tsv"
    # 건너뛴 경우에도 기록은 남긴다 — "숙주 제거를 안 했다" 자체가
    # 방법에 적어야 할 사실이다.
    {   print_versions
        echo "# bowtie2    : (실행 안 함 — HOST_BT2_IDX 가 비어 있음)"
        echo "# 처리       : 03_fastp 결과를 _clean_R{1,2} 이름으로 심볼릭 링크"
    } > "$STEP_DIR/VERSIONS.txt"
    log "DONE (건너뜀, 링크 ${#SAMPLES[@]} samples) -> $OUT_DIR"
    exit 0
fi

# =============================================================================
#  정상 경로 — bowtie2 로 숙주 제거
# =============================================================================
[ -f "$HOST_BT2_IDX.rev.1.bt2" ] || [ -f "$HOST_BT2_IDX.rev.1.bt2l" ] \
    || { echo "ERROR: bowtie2 index 없음: $HOST_BT2_IDX" >&2
         echo "       만들려면: bash setup/setup_databases.sh host <genome.fa> <이름>" >&2
         exit 1; }

export IN_DIR OUT_DIR LOG_DIR HOST_BT2_IDX BT2_OPTS THREADS NICE TASKSET

activate_env "$ENV_BOWTIE2"

log "START — ${#SAMPLES[@]} samples, JOBS=$JOBS THREADS=$THREADS (총 $((JOBS*THREADS))코어), nice=$NICE"
log "index: $HOST_BT2_IDX   opts: $BT2_OPTS"

run_host_removal () {
    set -o pipefail
    local s=$1
    local r1=$IN_DIR/${s}_R1.fastp.fastq.gz
    local r2=$IN_DIR/${s}_R2.fastp.fastq.gz
    local o=$OUT_DIR/$s
    [ -f "$r2" ] || { echo "$s SKIP: 짝 파일 없음"; return 0; }
    [ -s "${o}_clean_R2.fastq.gz" ] && { echo "$s already done"; return 0; }

    # --mm : index 를 mmap 으로 열어 동시 실행 샘플끼리 메모리를 공유한다
    #        (이게 없으면 index 메모리가 JOBS 배로 올라간다)
    # -f 12: read unmapped(4) + mate unmapped(8) → 둘 다 안 붙은 pair 만
    # -n   : 리드 이름에서 /1 /2 를 떼지 않는다 (하위 도구 호환)
    if run_nice bowtie2 $BT2_OPTS --mm -p "$THREADS" -x "$HOST_BT2_IDX" \
            -1 "$r1" -2 "$r2" 2> "$LOG_DIR/$s.bowtie2.log" \
       | samtools fastq -@ 2 -f 12 -n -0 /dev/null -s /dev/null \
            -1 "${o}_clean_R1.tmp.fastq.gz" -2 "${o}_clean_R2.tmp.fastq.gz" - \
            2> "$LOG_DIR/$s.samtools.log"
    then
        mv "${o}_clean_R1.tmp.fastq.gz" "${o}_clean_R1.fastq.gz"
        mv "${o}_clean_R2.tmp.fastq.gz" "${o}_clean_R2.fastq.gz"
        echo "$s done"
    else
        rm -f "${o}_clean_R1.tmp.fastq.gz" "${o}_clean_R2.tmp.fastq.gz"
        echo "$s FAIL (log: $LOG_DIR/$s.bowtie2.log)"
        return 1
    fi
}
export -f run_host_removal

printf '%s\0' "${SAMPLES[@]}" \
    | xargs -0 -P "$JOBS" -n 1 bash -c 'run_host_removal "$1"' _ \
    | tee "$LOG_DIR/run.out" || true

# ---- 요약표 -----------------------------------------------------------------
# bowtie2 로그의 "overall alignment rate" 가 곧 숙주 비율이다.
{
    printf 'sample\tpairs_in\thost_aln_rate_pct\tpairs_kept\tkept_pct\n'
    for s in "${SAMPLES[@]}"; do
        lg=$LOG_DIR/$s.bowtie2.log
        [ -s "$lg" ] || continue
        pin=$(grep -m1 'reads; of these:' "$lg" | awk '{print $1}')
        rate=$(grep -m1 'overall alignment rate' "$lg" | awk '{print $1}' | tr -d '%')
        kept=''
        if [ -s "$OUT_DIR/${s}_clean_R1.fastq.gz" ]; then
            kept=$(zcat "$OUT_DIR/${s}_clean_R1.fastq.gz" | awk 'END{print int(NR/4)}')
        fi
        pct=''
        [ -n "$pin" ] && [ -n "$kept" ] && [ "$pin" -gt 0 ] \
            && pct=$(awk -v a="$kept" -v b="$pin" 'BEGIN{printf "%.2f", 100*a/b}')
        printf '%s\t%s\t%s\t%s\t%s\n' "$s" "$pin" "$rate" "$kept" "$pct"
    done
} > "$STEP_DIR/host_removal_summary.tsv"

NDONE=$(ls -1 "$OUT_DIR"/*_clean_R2.fastq.gz 2>/dev/null | wc -l)
log "DONE — ${NDONE}/${#SAMPLES[@]} samples -> $OUT_DIR"
log "요약표: $STEP_DIR/host_removal_summary.tsv"
[ "$NDONE" -eq "${#SAMPLES[@]}" ] || log "주의: 끝나지 않은 샘플이 있습니다. $LOG_DIR/run.out 에서 FAIL 확인"

# ---- 이 단계가 실제로 쓴 버전·파라미터 기록 ----
{   print_versions
    echo "# bowtie2    : $(bowtie2 --version 2>&1 | head -1)  ($(command -v bowtie2))"
    echo "# samtools   : $(samtools --version 2>&1 | head -1)"
    echo "# index      : $HOST_BT2_IDX"
    echo "# 옵션       : bowtie2 $BT2_OPTS --mm -p $THREADS | samtools fastq -f 12 -n"
    echo "#              (-f 12 = 양쪽 다 unmapped 인 쌍만 남긴다)"
    echo "# jobs       : JOBS=$JOBS THREADS=$THREADS"
} > "$STEP_DIR/VERSIONS.txt"
