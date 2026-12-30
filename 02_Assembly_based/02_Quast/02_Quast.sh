#!/bin/bash
# =============================================================================
#  02_Assembly_based/02_Quast  QUAST — 조립 품질 평가
#
#  01_assembly 가 만든 컨티그를 평가한다. 샘플을 한 번에 넣어 **나란히 비교하는**
#  보고서를 만들고, ASSEMBLER=both 였으면 metaSPAdes 와 MEGAHIT 을 각각 평가해
#  어느 쪽이 이 데이터에 맞는지 볼 수 있게 한다.
#
#  **참조 유전체 없이 돌린다 (reference-free).** 메타게놈에는 "정답" 유전체가
#  없다. metaquast 의 참조 자동 검색은 네트워크로 유전체를 내려받아 결과를
#  바꾸므로 프로토콜에서는 쓰지 않는다. 그래서 오염·오조립 지표(misassembly,
#  genome fraction)는 나오지 않고, 연속성 지표(N50, 길이 분포)만 나온다.
#  이것이 메타게놈 조립 비교에서 실제로 쓰는 지표다.
#
#  입력 : 01_assembly/<도구>/contigs/<SAMPLE>.contigs.fa
#  출력 : 02_Quast/<도구>/report.html      ← 브라우저로 열어 비교
#         02_Quast/<도구>/report.tsv
#         02_Quast/assembly_comparison.tsv  도구·샘플 한 표
#
#  실행 : bash 02_Assembly_based/02_Quast/02_Quast.sh
# =============================================================================
set -eo pipefail
STEP_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
# config.sh 를 위로 올라가며 찾는다.
_cfg=$STEP_DIR; while [ "$_cfg" != / ] && [ ! -f "$_cfg/config.sh" ]; do _cfg=$(dirname "$_cfg"); done
[ -f "$_cfg/config.sh" ] || { echo "ERROR: config.sh 를 찾을 수 없습니다" >&2; exit 1; }
# shellcheck disable=SC1091
source "$_cfg/config.sh"

mkdir -p "$STEP_DIR"
activate_env "$ENV_QUAST"

# 컨티그가 실제로 있는 조립기만 평가한다
TOOLS=()
for t in metaspades megahit; do
    ls "$D_ASM/$t/contigs"/*.contigs.fa >/dev/null 2>&1 && TOOLS+=("$t")
done
[ "${#TOOLS[@]}" -gt 0 ] && :  || {
    echo "ERROR: 평가할 컨티그가 없습니다. 먼저 01_assembly 를 돌리세요 ($D_ASM)" >&2; exit 1; }

log "START — QUAST $(quast.py --version 2>&1 | grep -oE 'v[0-9.]+' | head -1), 대상: ${TOOLS[*]}"

for t in "${TOOLS[@]}"; do
    mapfile -t FA < <(ls "$D_ASM/$t/contigs"/*.contigs.fa | sort -V)
    # --labels 는 쉼표로 구분한다. 샘플명에 쉼표가 있으면 QUAST 가 깨지므로 바꿔 둔다.
    LABELS=$(for f in "${FA[@]}"; do b=$(basename "$f" .contigs.fa); echo -n "${b//,/_},"; done)
    LABELS=${LABELS%,}

    log "  [$t] ${#FA[@]} assemblies"
    # --min-contig  : 11 에서 이미 걸렀지만 보고서 기준을 맞춰 준다
    # --no-icarus   : 샘플이 많으면 Icarus 뷰어 생성이 매우 느리다. 보고서는 그대로 나온다
    # --space-efficient : 샘플별 상세 파일을 줄인다 (요약표는 유지)
    run_nice quast.py "${FA[@]}" \
        -o "$STEP_DIR/$t" \
        --labels "$LABELS" \
        --min-contig "$MIN_CONTIG" \
        -t "$(( JOBS * THREADS ))" \
        --no-icarus --space-efficient \
        > "$STEP_DIR/${t}.log" 2>&1 \
        || { echo "FAIL [$t] — $STEP_DIR/${t}.log 확인" >&2; exit 1; }

    [ -s "$STEP_DIR/$t/report.tsv" ] \
        || { echo "ERROR: [$t] report.tsv 가 없습니다 — $STEP_DIR/${t}.log 확인" >&2; exit 1; }
done

# ---- 도구·샘플을 한 표로 ------------------------------------------------------
# QUAST 의 report.tsv 는 지표가 행, 샘플이 열이다. 샘플을 행으로 뒤집어
# 01_assembly 의 assembly_stats.tsv 와 같은 모양으로 맞춘다.
python3 -I - "$STEP_DIR" "${TOOLS[@]}" <<'PY'
import sys, os
step, tools = sys.argv[1], sys.argv[2:]
want = ["# contigs", "Total length", "Largest contig", "N50", "N90",
        "GC (%)", "# contigs (>= 5000 bp)", "# contigs (>= 50000 bp)", "# N's per 100 kbp"]
rows = []
for t in tools:
    p = os.path.join(step, t, "report.tsv")
    if not os.path.exists(p):
        continue
    lines = [l.rstrip("\n").split("\t") for l in open(p)]
    samples = lines[0][1:]
    table = {l[0]: l[1:] for l in lines[1:]}
    for i, s in enumerate(samples):
        r = {"assembler": t, "sample": s}
        for w in want:
            v = table.get(w, [""] * len(samples))[i] if w in table else ""
            r[w] = v
        rows.append(r)
out = os.path.join(step, "assembly_comparison.tsv")
cols = ["assembler", "sample"] + want
with open(out, "w") as fh:
    fh.write("\t".join(cols) + "\n")
    for r in rows:
        fh.write("\t".join(str(r.get(c, "")) for c in cols) + "\n")
print(f"  비교표: {out}  ({len(rows)} rows)")

# 조립기별 N50 중앙값 — 어느 쪽이 나은지 한눈에
if len(tools) > 1:
    print("\n  조립기별 N50 중앙값")
    for t in tools:
        v = sorted(int(r["N50"]) for r in rows if r["assembler"] == t and r["N50"].isdigit())
        if v:
            med = v[len(v)//2] if len(v) % 2 else (v[len(v)//2 - 1] + v[len(v)//2]) // 2
            print(f"    {t:12s} N50 중앙값 {med:>9,} bp  (n={len(v)})")
PY

{
    print_versions
    echo "# quast      : $(quast.py --version 2>&1 | grep -oE 'QUAST v[0-9.]+' | head -1)"
    echo "# min contig : $MIN_CONTIG bp"
    echo "# 참조 유전체 : 쓰지 않음 (reference-free)"
} > "$STEP_DIR/VERSIONS.txt"

log "DONE -> $STEP_DIR"
for t in "${TOOLS[@]}"; do log "  보고서: $STEP_DIR/$t/report.html"; done
