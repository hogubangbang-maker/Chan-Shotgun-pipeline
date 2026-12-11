#!/bin/bash
# === 03 샘플별 결과를 샘플 × feature 표로 병합 ===
# Output: $PROJECT/01_read_based/merged/
#   metaphlan_merged.tsv
#   humann_{genefamilies,pathabundance,pathcoverage}.tsv        (RPK / 원본 단위)
#   humann_{genefamilies,pathabundance}_cpm.tsv                 (CPM 정규화)
#   *_unstratified.tsv / *_stratified.tsv                       (종별 기여 분리)

set -eo pipefail
REPO=$(cd "$(dirname "$0")/../.." && pwd)
source "$REPO/config.sh"
: "${PROJECT:?ERROR: export PROJECT=/path/to/project}"

P=$PROJECT/01_read_based
OUT=$P/merged
mkdir -p "$OUT"
activate_env "$ENV_HUMANN"

# 01_metaphlan.sh 를 돌렸을 때만 taxonomy 표도 병합
if ls "$P"/metaphlan/*/*_profile.tsv >/dev/null 2>&1; then
    merge_metaphlan_tables.py "$P"/metaphlan/*/*_profile.tsv -o "$OUT/metaphlan_merged.tsv"
fi

for t in genefamilies pathabundance pathcoverage; do
    humann_join_tables --input "$P/humann" --output "$OUT/humann_$t.tsv" --file_name "$t"
done
for t in genefamilies pathabundance; do
    humann_renorm_table --input "$OUT/humann_$t.tsv" --output "$OUT/humann_${t}_cpm.tsv" --units cpm
    humann_split_stratified_table --input "$OUT/humann_${t}_cpm.tsv" --output "$OUT"
done
echo "[$(date '+%F %T')] DONE -> $OUT"
