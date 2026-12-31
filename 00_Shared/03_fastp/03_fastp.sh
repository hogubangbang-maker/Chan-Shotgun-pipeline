#!/bin/bash
# =============================================================================
#  00_Shared/03_fastp  fastp — Illumina paired-end 리드 트리밍 (샘플 병렬)
#
#  입력 : $READS_DIR/<SAMPLE>$R1_SUF , <SAMPLE>$R2_SUF        (config.sh)
#  출력 : 03_fastp/fastq/<SAMPLE>_R{1,2}.fastp.fastq.gz
#         03_fastp/logs/<SAMPLE>.{json,html,log}
#         03_fastp/fastp_summary.tsv       샘플별 before/after 리드 수·Q30·중복률
#
#  실행 : bash 00_Shared/03_fastp/03_fastp.sh
#         JOBS=8 THREADS=4 bash 00_Shared/03_fastp/03_fastp.sh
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


require_path "$READS_DIR" "원시 리드 디렉터리 (config.sh 의 READS_DIR)"

OUT_DIR=$STEP_DIR/fastq
LOG_DIR=$STEP_DIR/logs
mkdir -p "$OUT_DIR" "$LOG_DIR"
export OUT_DIR LOG_DIR READS_DIR R1_SUF R2_SUF THREADS MIN_LEN NICE TASKSET

activate_env "$ENV_FASTP"

mapfile -t SAMPLES < <(sample_list "$READS_DIR" "$R1_SUF" | sort -V)
[ "${#SAMPLES[@]}" -gt 0 ] || { echo "ERROR: $READS_DIR 에 *$R1_SUF 파일이 없습니다" >&2; exit 1; }
log "START — ${#SAMPLES[@]} samples, JOBS=$JOBS THREADS=$THREADS (총 $((JOBS*THREADS))코어), nice=$NICE"

run_fastp () {
    local s=$1
    local r1=$READS_DIR/${s}${R1_SUF}
    local r2=$READS_DIR/${s}${R2_SUF}
    local o=$OUT_DIR/$s
    [ -f "$r2" ] || { echo "$s SKIP: 짝 파일 없음 ($r2)"; return 0; }
    [ -s "${o}_R2.fastp.fastq.gz" ] && { echo "$s already done"; return 0; }

    # .tmp 로 쓴 뒤 성공했을 때만 최종 이름으로 옮긴다 (중단 시 반쪽 파일 방지)
    if run_nice fastp -i "$r1" -I "$r2" \
            -o "${o}_R1.tmp.fastq.gz" -O "${o}_R2.tmp.fastq.gz" \
            --json "$LOG_DIR/$s.json" --html "$LOG_DIR/$s.html" \
            -w "$THREADS" --detect_adapter_for_pe --length_required "$MIN_LEN" \
            2> "$LOG_DIR/$s.log"
    then
        mv "${o}_R1.tmp.fastq.gz" "${o}_R1.fastp.fastq.gz"
        mv "${o}_R2.tmp.fastq.gz" "${o}_R2.fastp.fastq.gz"
        echo "$s done"
    else
        rm -f "${o}_R1.tmp.fastq.gz" "${o}_R2.tmp.fastq.gz"
        echo "$s FAIL (log: $LOG_DIR/$s.log)"
        return 1
    fi
}
export -f run_fastp

# 실패한 샘플이 있어도 나머지는 계속 돌린다. 실패 목록은 마지막에 센다.
printf '%s\0' "${SAMPLES[@]}" \
    | xargs -0 -P "$JOBS" -n 1 bash -c 'run_fastp "$1"' _ \
    | tee "$LOG_DIR/run.out" || true

# ---- 요약표 -----------------------------------------------------------------
# fastp 의 json 에서 before/after 를 뽑는다. 그림(09_stats)과 QC 판정에 쓴다.
python3 -I - "$LOG_DIR" "$STEP_DIR/fastp_summary.tsv" <<'PY'
import json, glob, os, sys
log_dir, out = sys.argv[1], sys.argv[2]
cols = ["sample","reads_before","reads_after","bases_before","bases_after",
        "q30_rate_before","q30_rate_after","read1_mean_len_after","duplication_rate"]
rows = []
for p in sorted(glob.glob(os.path.join(log_dir, "*.json"))):
    s = os.path.basename(p)[:-5]
    try:
        with open(p) as fh:
            d = json.load(fh)
    except Exception:
        continue
    b, a = d.get("summary", {}).get("before_filtering", {}), d.get("summary", {}).get("after_filtering", {})
    rows.append([s, b.get("total_reads"), a.get("total_reads"), b.get("total_bases"), a.get("total_bases"),
                 b.get("q30_rate"), a.get("q30_rate"), a.get("read1_mean_length"),
                 d.get("duplication", {}).get("rate")])
with open(out, "w") as fh:
    fh.write("\t".join(cols) + "\n")
    for r in rows:
        fh.write("\t".join("" if v is None else str(v) for v in r) + "\n")
print(f"요약표: {out}  ({len(rows)} samples)")
PY

NDONE=$(ls -1 "$OUT_DIR"/*_R2.fastp.fastq.gz 2>/dev/null | wc -l)
log "DONE — ${NDONE}/${#SAMPLES[@]} samples -> $OUT_DIR"
[ "$NDONE" -eq "${#SAMPLES[@]}" ] || log "주의: 끝나지 않은 샘플이 있습니다. $LOG_DIR/run.out 에서 FAIL 확인"

# ---- 이 단계가 실제로 쓴 버전·파라미터 기록 ----
{   print_versions
    echo "# fastp      : $(fastp --version 2>&1 | head -1)  ($(command -v fastp))"
    echo "# 옵션       : --detect_adapter_for_pe --length_required $MIN_LEN -w $THREADS"
    echo "# jobs       : JOBS=$JOBS THREADS=$THREADS"
} > "$STEP_DIR/VERSIONS.txt"
