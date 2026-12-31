#!/bin/bash
# =============================================================================
#  01_Read_based/02_humann  HUMAnN — 기능 프로필 (샘플 병렬)
#
#  MetaPhlAn 을 다시 돌리지 않는다. 01_metaphlan 의 프로필을
#  --taxonomic-profile 로 넘겨서 pangenome 선별 단계를 건너뛴다.
#  (HUMAnN 이 내부에 들고 있는 MetaPhlAn 은 3.0.14 라서, 그냥 두면 구버전으로
#   다시 돌린다. 반드시 넘겨야 한다.)
#
#  HUMAnN 은 단일 파일 입력만 받으므로 R1+R2 를 cat 으로 합쳐서 넣는다.
#  합친 파일은 샘플이 끝나는 즉시 지운다 (샘플당 원본 2배 디스크).
#
#  입력 : 04_host_removal/fastq/<SAMPLE>_clean_R{1,2}.fastq.gz
#         01_metaphlan/profiles/<SAMPLE>_profile.tsv
#  출력 : 02_humann/humann/<SAMPLE>/<SAMPLE>_{genefamilies,pathabundance,pathcoverage}.tsv
#         02_humann/logs/<SAMPLE>.humann.log
#         02_humann/timing.tsv            샘플당 소요 초
#
#  실행 : bash 01_Read_based/02_humann/02_humann.sh
#         JOBS=2 THREADS=12 bash 01_Read_based/02_humann/02_humann.sh
#
#  주의: HUMAnN 은 샘플당 메모리를 많이 쓴다 (UniRef90 DIAMOND 검색).
#        JOBS 를 3 이상으로 올리기 전에 free -g 로 여유를 확인할 것.
# =============================================================================
set -eo pipefail
START=$(date +%s)
STEP_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
# config.sh 를 위로 올라가며 찾는다.
# 경로를 ../.. 처럼 세어서 지정하면 디렉터리를 한 겹 옮길 때마다 조용히 깨진다
# (이 저장소가 실제로 그 버그로 전 스크립트가 안 돌던 적이 있다).
_cfg=$STEP_DIR; while [ "$_cfg" != / ] && [ ! -f "$_cfg/config.sh" ]; do _cfg=$(dirname "$_cfg"); done
[ -f "$_cfg/config.sh" ] || { echo "ERROR: config.sh 를 찾을 수 없습니다 ($STEP_DIR=$$STEP_DIR)" >&2; exit 1; }
# shellcheck disable=SC1091
source "$_cfg/config.sh"

# HUMAnN 은 메모리를 많이 쓰므로 기본 병렬도를 따로 둔다
JOBS=${HUMANN_JOBS:-2}
THREADS=${HUMANN_THREADS:-12}
MIN_DISK_GB=${MIN_DISK_GB:-50}

IN_DIR=$D_HOST/fastq
MPA_DIR=$D_MPA/profiles
require_path "$IN_DIR"  "04_host_removal 출력"
require_path "$MPA_DIR" "01_metaphlan 출력 (먼저 01_metaphlan/01_metaphlan.sh 를 돌리세요)"

OUT_BASE=$STEP_DIR/humann
LOG_DIR=$STEP_DIR/logs
TMP_BASE=$STEP_DIR/_combined_tmp
mkdir -p "$OUT_BASE" "$LOG_DIR" "$TMP_BASE"

activate_env "$ENV_HUMANN"

# ---- 사전 점검: 프로필 DB 버전이 HUMAnN 의 SGB 맵과 맞는가 -------------------
# HUMAnN 3.9 는 SGB→종 매핑표를 패키지 안에 고정으로 들고 있다.
# 프로필의 DB 버전이 그 맵보다 새로우면, 맵에 없는 SGB 는 pangenome 선별에서
# 통째로 빠진다. 조용히 빠지므로 여기서 미리 센다.
SGB_MAP=$(python3 -I -c "
import os, humann.config as c
print(c.sgb_to_species_file if os.path.exists(c.sgb_to_species_file) else '')
" 2>/dev/null || true)

FIRST_PROF=$(ls -1 "$MPA_DIR"/*_profile.tsv 2>/dev/null | head -1)
if [ -n "$FIRST_PROF" ] && [ -n "$SGB_MAP" ]; then
    PROF_DB=$(head -1 "$FIRST_PROF" | tr -d '#\r')
    log "프로필 DB : $PROF_DB"
    log "HUMAnN 맵 : $(basename "$SGB_MAP")"
    python3 -I - "$SGB_MAP" "$MPA_DIR" <<'PY'
import sys, glob, os
mapf, prof_dir = sys.argv[1], sys.argv[2]
known = set()
with open(mapf) as f:
    f.readline()
    for l in f:
        d = l.rstrip('\n').split('\t')
        if d and d[0]:
            known.add(d[0])
seen, miss, tot, tot_miss = set(), set(), 0.0, 0.0
for p in sorted(glob.glob(os.path.join(prof_dir, '*_profile.tsv'))):
    for l in open(p):
        if l.startswith('#') or '|t__' not in l:
            continue
        d = l.rstrip('\n').split('\t')
        sgb = d[0].split('|')[-1][3:]          # 't__SGB1234' -> 'SGB1234'
        try:
            ab = float(d[2])
        except (IndexError, ValueError):
            continue
        seen.add(sgb); tot += ab
        if sgb not in known:
            miss.add(sgb); tot_miss += ab
if not seen:
    print('  [점검] 프로필에 SGB(t__) 행이 없습니다 — 종 수준 프로필로 보입니다.')
    sys.exit(0)
pm = 100 * len(miss) / len(seen)
pa = 100 * tot_miss / max(tot, 1e-9)
print(f'  [점검] 검출 SGB {len(seen)}종 중 맵에 없는 것 {len(miss)}종 ({pm:.1f}%), '
      f'존재비 비중 {pa:.2f}%')
if pa >= 5:
    print('  *** 경고: DB 버전이 HUMAnN 의 SGB 맵과 어긋납니다. ***')
    print('  *** 위 비중만큼의 균이 pangenome 선별에서 빠집니다.        ***')
    print('  *** config.sh 의 METAPHLAN_DB 주석을 읽고 결정하세요.      ***')
PY
fi

# STEP_DIR 도 export 한다 — run_humann 이 xargs 서브셸에서 돌기 때문에,
# 빼면 df 검사와 timing.tsv 경로가 빈 문자열이 되어 전 샘플이 실패한다.
export STEP_DIR IN_DIR MPA_DIR OUT_BASE LOG_DIR TMP_BASE THREADS MIN_DISK_GB NICE TASKSET

# DB 경로를 config 에서 지정했을 때만 옵션으로 넘긴다 (비우면 HUMAnN 기본 경로)
HUMANN_DB_OPTS=""
[ -n "${HUMANN_NUC_DB:-}"  ] && [ -d "$HUMANN_NUC_DB"  ] && HUMANN_DB_OPTS+=" --nucleotide-database $HUMANN_NUC_DB"
[ -n "${HUMANN_PROT_DB:-}" ] && [ -d "$HUMANN_PROT_DB" ] && HUMANN_DB_OPTS+=" --protein-database $HUMANN_PROT_DB"
export HUMANN_DB_OPTS

mapfile -t SAMPLES < <(sample_list "$IN_DIR" "_clean_R1.fastq.gz" | sort -V)
[ "${#SAMPLES[@]}" -gt 0 ] || { echo "ERROR: $IN_DIR 에 clean 리드가 없습니다" >&2; exit 1; }
[ -s "$STEP_DIR/timing.tsv" ] || printf 'sample\tseconds\tstatus\n' > "$STEP_DIR/timing.tsv"
log "START — ${#SAMPLES[@]} samples, JOBS=$JOBS THREADS=$THREADS (총 $((JOBS*THREADS))코어), nice=$NICE"
log "DB opts:${HUMANN_DB_OPTS:- (HUMAnN 기본)}"

run_humann () {
    local s=$1
    local r1=$IN_DIR/${s}_clean_R1.fastq.gz
    local r2=$IN_DIR/${s}_clean_R2.fastq.gz
    local o=$OUT_BASE/$s
    local comb=$TMP_BASE/$s.fastq.gz      # 결과 파일명은 이 이름에서 나온다
    local mpa=$MPA_DIR/${s}_profile.tsv

    [ -f "$r2" ] || { echo "$s SKIP: 짝 파일 없음"; return 0; }
    if [ -s "$o/${s}_genefamilies.tsv" ] && [ -s "$o/${s}_pathabundance.tsv" ] \
       && [ -s "$o/${s}_pathcoverage.tsv" ]; then
        echo "$s already done"; return 0
    fi
    [ -s "$mpa" ] || { echo "$s FAIL: MetaPhlAn 프로필 없음 ($mpa)"; return 1; }

    local avail
    avail=$(df --output=avail -BG "$STEP_DIR" | tail -1 | tr -dc '0-9')
    [ "${avail:-0}" -ge "$MIN_DISK_GB" ] \
        || { echo "$s FAIL: 디스크 여유 ${avail}GB < ${MIN_DISK_GB}GB"; return 1; }

    mkdir -p "$o"
    # 합친 파일은 성공·실패·중단 어느 쪽이든 반드시 지운다
    trap 'rm -f "$comb"' RETURN
    local t0; t0=$(date +%s)

    if cat "$r1" "$r2" > "$comb" \
       && run_nice humann --input "$comb" --output "$o" --threads "$THREADS" \
            --taxonomic-profile "$mpa" \
            $HUMANN_DB_OPTS \
            --remove-temp-output > "$LOG_DIR/$s.humann.log" 2>&1
    then
        printf '%s\t%s\tOK\n' "$s" "$(( $(date +%s) - t0 ))" >> "$STEP_DIR/timing.tsv"
        echo "$s done"
    else
        printf '%s\t%s\tFAIL\n' "$s" "$(( $(date +%s) - t0 ))" >> "$STEP_DIR/timing.tsv"
        # 실패해도 남는 대용량 tmp_* 를 치운다 (디스크 재고갈 방지)
        find "$o" -maxdepth 2 -type d -name 'tmp_*' -exec rm -rf {} + 2>/dev/null || true
        echo "$s FAIL (log: $LOG_DIR/$s.humann.log)"
        return 1
    fi
}
export -f run_humann

printf '%s\0' "${SAMPLES[@]}" \
    | xargs -0 -P "$JOBS" -n 1 bash -c 'run_humann "$1"' _ \
    | tee "$LOG_DIR/run.out" || true

rmdir "$TMP_BASE" 2>/dev/null || true
NDONE=$(ls -1 "$OUT_BASE"/*/*_pathabundance.tsv 2>/dev/null | wc -l)
log "DONE — ${NDONE}/${#SAMPLES[@]} samples (총 $(( ($(date +%s) - START) / 60 ))분) -> $OUT_BASE"
[ "$NDONE" -eq "${#SAMPLES[@]}" ] || log "주의: 끝나지 않은 샘플이 있습니다. $LOG_DIR/run.out 에서 FAIL 확인"

# ---- 이 단계가 실제로 쓴 버전·파라미터 기록 ----
{   print_versions
    echo "# humann     : $(humann --version 2>&1 | head -1)  ($(command -v humann))"
    echo "# nucleotide : ${HUMANN_NUC_DB:-(HUMAnN 기본 경로)}"
    echo "# protein    : ${HUMANN_PROT_DB:-(HUMAnN 기본 경로)}"
    echo "# 분류 프로필: $MPA_DIR  (--taxonomic-profile 로 재사용, MetaPhlAn 재실행 안 함)"
    # 이 스크립트는 HUMANN_JOBS/HUMANN_THREADS 를 JOBS/THREADS 로 받아 쓴다.
    # 원래 이름을 그대로 찍으면 기본값으로 돌았을 때 빈 칸이 나온다.
    echo "# jobs       : HUMANN_JOBS=$JOBS x HUMANN_THREADS=$THREADS"
    echo "# 디스크 하한: ${MIN_DISK_GB}GB"
} > "$STEP_DIR/VERSIONS.txt"
