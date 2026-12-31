#!/bin/bash
# =============================================================================
#  02_Assembly_based/02_Quast  QUAST — 조립 품질 평가
#
#  01_assembly 가 만든 컨티그를 평가한다. 샘플을 한 번에 넣어 **한 보고서에
#  나란히** 놓는다 — 샘플 50개면 report.html 한 장에 50열이 들어간다.
#
#  **참조 유전체 없이 돌린다 (reference-free).** 메타게놈에는 "정답" 유전체가
#  없다. metaquast 의 참조 자동 검색은 네트워크로 유전체를 내려받아 결과를
#  바꾸므로 프로토콜에서는 쓰지 않는다. 그래서 오염·오조립 지표(misassembly,
#  genome fraction)는 나오지 않고, 연속성 지표(N50, 길이 분포)만 나온다.
#  이것이 메타게놈 조립 비교에서 실제로 쓰는 지표다.
#
#  입력 : 01_assembly/contigs/<SAMPLE>.contigs.fa
#  출력 : 02_Quast/report.html             ← 브라우저로 열어 비교 (샘플이 열)
#         02_Quast/report.tsv                 지표=행, 샘플=열
#         02_Quast/transposed_report.tsv      샘플=행 — 표로 쓰기 편한 쪽
#         02_Quast/VERSIONS.txt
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

CONTIG_DIR=$D_ASM/contigs
mapfile -t FA < <(ls "$CONTIG_DIR"/*.contigs.fa 2>/dev/null | sort -V)
[ "${#FA[@]}" -gt 0 ] \
    || { echo "ERROR: 평가할 컨티그가 없습니다. 먼저 01_assembly 를 돌리세요 ($CONTIG_DIR)" >&2; exit 1; }

# --labels 는 쉼표로 구분한다. 샘플명에 쉼표가 있으면 QUAST 가 깨지므로 바꿔 둔다.
LABELS=$(for f in "${FA[@]}"; do b=$(basename "$f" .contigs.fa); echo -n "${b//,/_},"; done)
LABELS=${LABELS%,}

log "START — QUAST $(quast.py --version 2>&1 | grep -oE 'v[0-9.]+' | head -1), ${#FA[@]} assemblies"

# --min-contig      : 01_assembly 에서 이미 걸렀지만 보고서 기준을 맞춰 준다
# --no-icarus       : 샘플이 많으면 Icarus 뷰어 생성이 매우 느리다. 보고서는 그대로 나온다
# --space-efficient : 샘플별 상세 파일을 줄인다 (요약표는 유지)
run_nice quast.py "${FA[@]}" \
    -o "$STEP_DIR" \
    --labels "$LABELS" \
    --min-contig "$MIN_CONTIG" \
    -t "$(( JOBS * THREADS ))" \
    --no-icarus --space-efficient \
    > "$STEP_DIR/quast_run.log" 2>&1 \
    || { echo "FAIL — $STEP_DIR/quast_run.log 확인" >&2; exit 1; }

[ -s "$STEP_DIR/report.tsv" ] \
    || { echo "ERROR: report.tsv 가 없습니다 — $STEP_DIR/quast_run.log 확인" >&2; exit 1; }

# ---- 한눈에 보는 요약 --------------------------------------------------------
# QUAST 가 transposed_report.tsv (샘플=행) 를 이미 내주므로 표를 따로 만들지
# 않는다. 여기서는 전체 분포만 찍어 준다 — 어느 샘플이 유난히 나쁜지 보려고.
python3 -I - "$STEP_DIR/transposed_report.tsv" <<'PY'
import sys, os
p = sys.argv[1]
if not os.path.exists(p):
    sys.exit(0)
rows = [l.rstrip("\n").split("\t") for l in open(p) if l.strip()]
head, body = rows[0], rows[1:]
def col(name):
    if name not in head:
        return []
    i = head.index(name)
    out = []
    for r in body:
        try:
            out.append(float(r[i]))
        except (ValueError, IndexError):
            pass
    return out
def med(v):
    v = sorted(v)
    n = len(v)
    return v[n // 2] if n % 2 else (v[n // 2 - 1] + v[n // 2]) / 2
print("\n  샘플 %d개 요약 (중앙값 [최소 ~ 최대])" % len(body))
for name, unit in [("# contigs", ""), ("Total length", " bp"),
                   ("Largest contig", " bp"), ("N50", " bp")]:
    v = col(name)
    if v:
        print("    %-15s %12s%s   [%s ~ %s]"
              % (name, format(int(med(v)), ","), unit,
                 format(int(min(v)), ","), format(int(max(v)), ",")))
PY

# ---- 이 단계가 실제로 쓴 버전·파라미터 기록 ----
{   print_versions
    echo "# quast      : $(quast.py --version 2>&1 | grep -oE 'QUAST v[0-9.]+' | head -1)"
    echo "# 입력       : $CONTIG_DIR  (${#FA[@]} assemblies)"
    echo "# min contig : $MIN_CONTIG bp"
    echo "# 참조 유전체 : 쓰지 않음 (reference-free)"
} > "$STEP_DIR/VERSIONS.txt"

log "DONE -> $STEP_DIR/report.html"
log "  표로 쓰실 거면: $STEP_DIR/transposed_report.tsv  (샘플이 행)"
