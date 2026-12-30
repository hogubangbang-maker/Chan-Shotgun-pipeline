#!/bin/bash
# =============================================================================
#  01_Read_based/01_metaphlan  MetaPhlAn — 리드 수준 분류 프로필 (샘플 병렬)
#
#  이 단계의 프로필은 두 가지로 쓰인다:
#    (1) 종·속 조성 분석 그 자체                     → 03_merge 에서 합침
#    (2) 02_humann 의 --taxonomic-profile 입력       → MetaPhlAn 을 두 번 돌리지 않는다
#  그래서 DB 버전이 HUMAnN 과 맞아야 한다. config.sh 의 METAPHLAN_DB 주석 참고.
#
#  입력 : 04_host_removal/fastq/<SAMPLE>_clean_R{1,2}.fastq.gz
#  출력 : 01_metaphlan/profiles/<SAMPLE>_profile.tsv
#         01_metaphlan/mapout/<SAMPLE>.mapout.bz2    리드→마커 매핑 (재프로파일링용)
#         01_metaphlan/sam/<SAMPLE>.sam.bz2          StrainPhlAn 용 (SAVE_SAM=1 일 때)
#         01_metaphlan/logs/<SAMPLE>.log
#
#  실행 : bash 01_Read_based/01_metaphlan/01_metaphlan.sh
#         SAVE_SAM=1 bash 01_Read_based/01_metaphlan/01_metaphlan.sh      # SAM 도 남기기
#
#  SAVE_SAM 기본값은 0 (디스크 안전). 다만 알아둘 것:
#    StrainPhlAn(균주 수준 분석)은 이 SAM 에서만 시작할 수 있다. 나중에 균주
#    분석을 하기로 하면 MetaPhlAn 을 전 샘플 다시 돌려야 하고, 그 비용이 보통
#    디스크값보다 훨씬 크다. 균주 분석 가능성이 있으면 처음부터 1 로 둘 것.
#    (SAM 은 샘플당 수백 MB ~ 수 GB.)
#  mapout 은 항상 남긴다 — 작고, 같은 DB 로 재프로파일링할 때 정렬을 건너뛴다.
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

SAVE_SAM=${SAVE_SAM:-0}

IN_DIR=$D_HOST/fastq
require_path "$IN_DIR" "04_host_removal 출력 (먼저 04_host_removal/04_host_removal.sh 를 돌리세요)"
require_path "$METAPHLAN_DB" "MetaPhlAn DB 디렉터리"
require_path "$METAPHLAN_DB/$METAPHLAN_INDEX.pkl" "MetaPhlAn index ($METAPHLAN_INDEX)"

OUT_DIR=$STEP_DIR/profiles
MAP_DIR=$STEP_DIR/mapout
SAM_DIR=$STEP_DIR/sam
LOG_DIR=$STEP_DIR/logs
mkdir -p "$OUT_DIR" "$MAP_DIR" "$LOG_DIR"
[ "$SAVE_SAM" = 1 ] && mkdir -p "$SAM_DIR"

activate_env "$ENV_METAPHLAN"

# ---- 버전에 따라 DB 플래그가 다르다 ------------------------------------------
#   4.1.x : --bowtie2db <dir>  --bowtie2out <file>  --input_type bowtie2out
#   4.2.x : --db_dir     <dir>  --mapout     <file>  --input_type mapout
# 어느 쪽을 쓰든 결과 프로필 형식은 같다. config.sh 에서 env 를 바꿔도 돌아가게 한다.
MPA_VER=$(metaphlan --version 2>&1 | grep -oE '[0-9]+\.[0-9]+\.[0-9]+' | head -1)
case "$MPA_VER" in
    4.2.*|4.3.*|5.*) DB_FLAG="--db_dir";    MAP_FLAG="--mapout";     MAP_EXT="mapout" ;;
    4.0.*|4.1.*)     DB_FLAG="--bowtie2db"; MAP_FLAG="--bowtie2out"; MAP_EXT="bowtie2" ;;
    *) echo "ERROR: 지원하지 않는 MetaPhlAn 버전: '$MPA_VER' (4.0~4.3 을 기대)" >&2; exit 1 ;;
esac
export DB_FLAG MAP_FLAG MAP_EXT
export IN_DIR OUT_DIR MAP_DIR SAM_DIR LOG_DIR METAPHLAN_DB METAPHLAN_INDEX THREADS SAVE_SAM NICE TASKSET

mapfile -t SAMPLES < <(sample_list "$IN_DIR" "_clean_R1.fastq.gz" | sort -V)
[ "${#SAMPLES[@]}" -gt 0 ] || { echo "ERROR: $IN_DIR 에 clean 리드가 없습니다" >&2; exit 1; }
log "START — ${#SAMPLES[@]} samples, JOBS=$JOBS THREADS=$THREADS (총 $((JOBS*THREADS))코어), nice=$NICE"
log "MetaPhlAn $MPA_VER  ($DB_FLAG)  index=$METAPHLAN_INDEX  SAVE_SAM=$SAVE_SAM"

run_metaphlan () {
    local s=$1
    local r1=$IN_DIR/${s}_clean_R1.fastq.gz
    local r2=$IN_DIR/${s}_clean_R2.fastq.gz
    local prof=$OUT_DIR/${s}_profile.tsv
    local mapf=$MAP_DIR/${s}.${MAP_EXT}.bz2
    [ -f "$r2" ] || { echo "$s SKIP: 짝 파일 없음"; return 0; }
    [ -s "$prof" ] && { echo "$s already done"; return 0; }

    local sam_opt=()
    [ "$SAVE_SAM" = 1 ] && sam_opt=(-s "$SAM_DIR/${s}.sam.bz2")

    # mapout 이 남아 있으면 MetaPhlAn 이 재사용을 시도하다 충돌한다. 지우고 간다.
    rm -f "$mapf"

    # --sample_id : 프로필 헤더에 샘플명을 박는다. 나중에 합칠 때 열 이름이 된다.
    if run_nice metaphlan "$r1,$r2" --input_type fastq \
            --nproc "$THREADS" \
            "$DB_FLAG" "$METAPHLAN_DB" -x "$METAPHLAN_INDEX" \
            "$MAP_FLAG" "$mapf" "${sam_opt[@]}" \
            --sample_id_key SampleID --sample_id "$s" \
            -o "$prof.tmp" > "$LOG_DIR/$s.log" 2>&1
    then
        mv "$prof.tmp" "$prof"
        echo "$s done"
    else
        rm -f "$prof.tmp"
        echo "$s FAIL (log: $LOG_DIR/$s.log)"
        return 1
    fi
}
export -f run_metaphlan

printf '%s\0' "${SAMPLES[@]}" \
    | xargs -0 -P "$JOBS" -n 1 bash -c 'run_metaphlan "$1"' _ \
    | tee "$LOG_DIR/run.out" || true

# ---- 재현용 기록 -------------------------------------------------------------
{
    print_versions
    echo "# metaphlan  : $MPA_VER ($(command -v metaphlan))"
    echo "# db flag    : $DB_FLAG $METAPHLAN_DB -x $METAPHLAN_INDEX"
    echo "# save sam   : $SAVE_SAM"
} > "$STEP_DIR/VERSIONS.txt"

NDONE=$(ls -1 "$OUT_DIR"/*_profile.tsv 2>/dev/null | wc -l)
log "DONE — ${NDONE}/${#SAMPLES[@]} samples -> $OUT_DIR"
[ "$NDONE" -eq "${#SAMPLES[@]}" ] || log "주의: 끝나지 않은 샘플이 있습니다. $LOG_DIR/run.out 에서 FAIL 확인"
