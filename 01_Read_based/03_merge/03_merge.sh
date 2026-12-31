#!/bin/bash
# =============================================================================
#  01_Read_based/03_merge  Merge — 샘플별 결과를 "샘플 x feature" 표로 합친다
#
#  env 를 번갈아 켜지 않고 각 env 의 실행 파일을 직접 부른다
#  (merge_metaphlan_tables.py 는 metaphlan env, humann_* 는 humann env 에 있다).
#
#  입력 : 01_metaphlan/profiles/*_profile.tsv
#         02_humann/humann/<SAMPLE>/<SAMPLE>_*.tsv
#  출력 : 03_merge/tables/
#    분류 (MetaPhlAn)
#      metaphlan_merged.tsv                 전 수준 통합 (relative abundance, %)
#      metaphlan_{species,genus,phylum}.tsv  수준별로 자른 것
#    기능 (HUMAnN)
#      humann_{genefamilies,pathabundance,pathcoverage}.tsv   RPK / 원단위
#      humann_{genefamilies,pathabundance}_cpm.tsv            CPM 정규화
#      *_unstratified.tsv / *_stratified.tsv                  종별 기여 분리
#    KEGG
#      ko_rpk.tsv   ko_cpm.tsv   ko_cpm_unstratified.tsv
#
#  실행 : bash 01_Read_based/03_merge/03_merge.sh
#
#  단위: HUMAnN 은 CPM 을 주 단위로 쓴다 (리드 깊이 보정).
#        세포당 카피수(copies/cell)가 필요하면 06_microbecensus → 07_percell.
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

MPA_DIR=$D_MPA/profiles
HUM_DIR=$D_HUMANN/humann
OUT=$STEP_DIR/tables
LOG_DIR=$STEP_DIR/logs
mkdir -p "$OUT" "$LOG_DIR"

MPA_BIN=$CONDA_BASE/envs/$ENV_METAPHLAN/bin
HUM_BIN=$CONDA_BASE/envs/$ENV_HUMANN/bin
require_path "$HUM_BIN/humann_join_tables" "humann_join_tables ($ENV_HUMANN env)"

# ---- 1) MetaPhlAn 분류표 -----------------------------------------------------
if ls "$MPA_DIR"/*_profile.tsv >/dev/null 2>&1; then
    NPROF=$(ls -1 "$MPA_DIR"/*_profile.tsv | wc -l)
    log "MetaPhlAn 병합 — $NPROF profiles"
    run_nice "$MPA_BIN/merge_metaphlan_tables.py" "$MPA_DIR"/*_profile.tsv \
        -o "$OUT/metaphlan_merged.tsv" > "$LOG_DIR/merge_metaphlan.log" 2>&1

    # 수준별로 자른다. clade_name 의 마지막 접두사로 판별하고, 그 수준의 행만 남긴다.
    python3 -I - "$OUT/metaphlan_merged.tsv" "$OUT" <<'PY'
import sys, os
src, outdir = sys.argv[1], sys.argv[2]
levels = {'species': 's__', 'genus': 'g__', 'phylum': 'p__'}
with open(src) as f:
    lines = [l.rstrip('\n') for l in f]
# 주석(#) 을 걷어내고 clade_name 으로 시작하는 헤더를 찾는다
hdr_i = next(i for i, l in enumerate(lines) if l.split('\t')[0] in ('clade_name', 'taxonomy'))
hdr = lines[hdr_i]
body = [l for l in lines[hdr_i + 1:] if l and not l.startswith('#')]
for name, pref in levels.items():
    # 그 수준이 마지막 칸인 행만 (예: species 는 s__ 로 끝나고 t__ 가 없는 행)
    keep = [l for l in body if l.split('\t')[0].split('|')[-1].startswith(pref)]
    out = os.path.join(outdir, f'metaphlan_{name}.tsv')
    with open(out, 'w') as fh:
        fh.write(hdr + '\n')
        fh.write('\n'.join(keep) + ('\n' if keep else ''))
    print(f'  {name:8s} {len(keep):6d} rows -> {os.path.basename(out)}')
PY
else
    log "주의: $MPA_DIR 에 프로필이 없어 분류표는 건너뜁니다"
fi

# ---- 2) HUMAnN 기능표 --------------------------------------------------------
# 02_humann 을 아직 안 돌렸으면 여기서 멈추지 않고 분류표만 남기고 끝낸다.
# (분류만 필요한 경우가 있고, 그때 04 가 실패로 끝나면 run_all 이 멈춘다)
NHUM=$(ls -1 "$HUM_DIR"/*/*_pathabundance.tsv 2>/dev/null | wc -l)
if [ "$NHUM" -eq 0 ]; then
    log "HUMAnN 결과가 없어 기능표·KO 는 건너뜁니다 ($HUM_DIR)"
    log "      기능 분석이 필요하면 02_humann/02_humann.sh 를 먼저 돌리세요"
    log "DONE (분류표만) -> $OUT"
    ls -la "$OUT" | tail -n +2
    exit 0
fi
log "HUMAnN 병합 — $NHUM samples"

# --search-subdirectories 가 반드시 있어야 한다.
# 02_humann 은 샘플마다 폴더를 만들어 humann/<S>/<S>_*.tsv 로 쓰는데,
# humann_join_tables 는 기본적으로 --input 바로 밑만 보고 하위 폴더를 뒤지지 않는다.
# 빼면 "Zero gene tables were found to join" 을 찍고도 **종료코드 0 으로 끝나서**,
# 파일이 없는 채로 다음 단계가 돌아간다.
for t in genefamilies pathabundance pathcoverage; do
    run_nice "$HUM_BIN/humann_join_tables" --input "$HUM_DIR" --search-subdirectories \
        --output "$OUT/humann_$t.tsv" --file_name "$t" \
        > "$LOG_DIR/join_$t.log" 2>&1
    # join 이 조용히 실패할 수 있으므로 결과 파일을 직접 확인한다
    [ -s "$OUT/humann_$t.tsv" ] \
        || { echo "ERROR: humann_$t.tsv 가 만들어지지 않았습니다 — $LOG_DIR/join_$t.log 확인" >&2; exit 1; }
    log "  joined: humann_$t.tsv ($(( $(wc -l < "$OUT/humann_$t.tsv") - 1 )) rows)"
done

# pathcoverage 는 비율이라 CPM 정규화 대상이 아니다
for t in genefamilies pathabundance; do
    run_nice "$HUM_BIN/humann_renorm_table" --input "$OUT/humann_$t.tsv" \
        --output "$OUT/humann_${t}_cpm.tsv" --units cpm \
        > "$LOG_DIR/renorm_$t.log" 2>&1
    run_nice "$HUM_BIN/humann_split_stratified_table" \
        --input "$OUT/humann_${t}_cpm.tsv" --output "$OUT" \
        > "$LOG_DIR/split_$t.log" 2>&1
    log "  cpm + stratified split: humann_${t}_cpm.tsv"
done

# ---- 3) KEGG KO 재집계 -------------------------------------------------------
# UniRef90 유전자군(RPK) → KO 합산 → KO 수준에서 CPM 정규화.
# 순서가 중요하다: RPK 상태에서 합쳐야 가중이 맞는다. CPM 먼저 하면 안 된다.
if [ -s "$KO_MAP" ]; then
    log "KO 재집계 — $(basename "$KO_MAP")"
    KO_DIR=$STEP_DIR/ko_per_sample
    mkdir -p "$KO_DIR"
    export KO_DIR KO_MAP HUM_BIN LOG_DIR NICE TASKSET

    regroup_one () {
        local s=$1
        local gf=$2
        [ -s "$KO_DIR/${s}_ko.tsv" ] && { echo "$s already done"; return 0; }
        if run_nice "$HUM_BIN/humann_regroup_table" -i "$gf" -c "$KO_MAP" \
                -o "$KO_DIR/${s}_ko.tsv.tmp" > "$LOG_DIR/regroup_$s.log" 2>&1
        then
            mv "$KO_DIR/${s}_ko.tsv.tmp" "$KO_DIR/${s}_ko.tsv"; echo "$s done"
        else
            rm -f "$KO_DIR/${s}_ko.tsv.tmp"; echo "$s FAIL"; return 1
        fi
    }
    export -f regroup_one

    find "$HUM_DIR" -mindepth 2 -maxdepth 2 -name '*_genefamilies.tsv' -print0 \
        | xargs -0 -P "$JOBS" -n 1 bash -c \
            's=$(basename "$1" _genefamilies.tsv); regroup_one "$s" "$1"' _ \
        | tee "$LOG_DIR/regroup.out" || true

    if ls "$KO_DIR"/*_ko.tsv >/dev/null 2>&1; then
        # KO 파일은 한 폴더에 평평하게 있으므로 --search-subdirectories 가 필요 없다
        run_nice "$HUM_BIN/humann_join_tables" --input "$KO_DIR" \
            --output "$OUT/ko_rpk.tsv" --file_name _ko \
            > "$LOG_DIR/join_ko.log" 2>&1
        [ -s "$OUT/ko_rpk.tsv" ] \
            || { echo "ERROR: ko_rpk.tsv 가 만들어지지 않았습니다 — $LOG_DIR/join_ko.log 확인" >&2; exit 1; }
        run_nice "$HUM_BIN/humann_renorm_table" --input "$OUT/ko_rpk.tsv" \
            --output "$OUT/ko_cpm.tsv" --units cpm > "$LOG_DIR/renorm_ko.log" 2>&1
        run_nice "$HUM_BIN/humann_split_stratified_table" \
            --input "$OUT/ko_cpm.tsv" --output "$OUT" > "$LOG_DIR/split_ko.log" 2>&1
        log "  ko_rpk.tsv / ko_cpm.tsv / ko_cpm_unstratified.tsv"
    fi
else
    log "주의: KO_MAP 이 없어 KO 재집계를 건너뜁니다 ($KO_MAP)"
    log "      map_ko_uniref90.txt.gz 는 humann_databases --download utility_mapping 으로 받습니다"
fi

# ---- 4) 열 이름 정리 ---------------------------------------------------------
# HUMAnN 은 열 이름에 '_Abundance-RPKs' 같은 접미사를 붙인다. 샘플명만 남긴다.
python3 -I - "$OUT" <<'PY'
import glob, os, re, sys
outdir = sys.argv[1]
pat = re.compile(r'_(Abundance[-\w]*|Coverage|RPKs?)$', re.I)
n = 0
for p in sorted(glob.glob(os.path.join(outdir, '*.tsv'))):
    if os.path.basename(p).startswith('metaphlan_'):
        continue
    with open(p) as f:
        lines = f.readlines()
    if not lines:
        continue
    cells = lines[0].rstrip('\n').split('\t')
    new = [cells[0]] + [pat.sub('', c) for c in cells[1:]]
    if new != cells:
        lines[0] = '\t'.join(new) + '\n'
        with open(p, 'w') as f:
            f.writelines(lines)
        n += 1
print(f'  열 이름 정리: {n} 파일')
PY

log "DONE -> $OUT"
ls -la "$OUT" | tail -n +2

# ---- 이 단계가 실제로 쓴 버전·파라미터 기록 ----
{   print_versions
    echo "# humann_join_tables / humann_renorm_table : $HUM_BIN"
    echo "# merge_metaphlan_tables                   : $MPA_BIN"
    echo "# KO 매핑    : ${KO_MAP:-(없음 — KO 변환 건너뜀)}"
    echo "# 정규화     : CPM (humann_renorm_table --units cpm)"
} > "$STEP_DIR/VERSIONS.txt"
