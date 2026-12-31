#!/bin/bash
# =============================================================================
#  00_Shared/01_fastqc  FastQC — 리드 품질 점검
#
#  이 단계는 **여러 번 돌리도록** 만들어졌다. 돌릴 때마다 그 시점에 존재하는
#  리드를 전부 찾아서, 단계별로 나눠 보고서를 만든다.
#
#    raw/      원시 리드            (언제든)
#    trimmed/  03_fastp 결과        (02 를 돌린 뒤)
#    clean/    04_host_removal 결과 (03 을 돌린 뒤)
#
#  그래서 보통 두 번 돌린다 — 처음에 raw 를 보고, 전처리가 끝난 뒤 다시 돌려
#  trimmed·clean 까지 채운다. 이미 만든 보고서는 건너뛴다.
#
#  출력 : 01_fastqc/{raw,trimmed,clean}/<SAMPLE>_*_fastqc.{html,zip}
#         02_multiqc 가 이걸 모아 한 장으로 만든다.
#
#  실행 : bash 00_Shared/01_fastqc/01_fastqc.sh
#         TARGETS="raw" bash 00_Shared/01_fastqc/01_fastqc.sh   # raw 만
# =============================================================================
set -eo pipefail
STEP_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
# config.sh 를 위로 올라가며 찾는다.
_cfg=$STEP_DIR; while [ "$_cfg" != / ] && [ ! -f "$_cfg/config.sh" ]; do _cfg=$(dirname "$_cfg"); done
[ -f "$_cfg/config.sh" ] || { echo "ERROR: config.sh 를 찾을 수 없습니다" >&2; exit 1; }
# shellcheck disable=SC1091
source "$_cfg/config.sh"

TARGETS=${TARGETS:-"raw trimmed clean"}

LOG_DIR=$STEP_DIR/logs
mkdir -p "$LOG_DIR"
activate_env "$ENV_FASTQC"

log "START — FastQC $(fastqc --version 2>&1 | awk '{print $2}'), 대상: $TARGETS"

TOTAL=0
shopt -s nullglob

for t in $TARGETS; do
    # 패턴은 **반드시 배열로** 둔다. 공백으로 이은 문자열을 `for g in $PAT` 로
    # 펼치면, nullglob 이 켜진 상태에서는 패턴이 현재 디렉터리에 대해 글롭되어
    # 하나도 안 맞으면 통째로 사라진다 → 파일을 0개로 보고 "이미 완료" 를 찍는다.
    # (실제로 그래서 FastQC 가 한 번도 안 돌고 통과한 적이 있다.)
    case "$t" in
        raw)     SRC=$READS_DIR;      PATS=("*${R1_SUF}" "*${R2_SUF}") ;;
        trimmed) SRC=$D_FASTP/fastq;  PATS=("*.fastp.fastq.gz") ;;
        clean)   SRC=$D_HOST/fastq;   PATS=("*_clean_R*.fastq.gz") ;;
        *) echo "ERROR: 모르는 대상 '$t' (raw|trimmed|clean)" >&2; exit 1 ;;
    esac

    [ -d "$SRC" ] || { log "  [$t] 건너뜀 — $SRC 없음"; continue; }

    # 대상 파일 전부와, 그중 아직 보고서가 없는 것
    ALL=(); FILES=()
    for g in "${PATS[@]}"; do
        for f in "$SRC"/$g; do          # 여기서만 의도적으로 글롭한다
            ALL+=("$f")
            # FastQC 보고서 이름: <파일명에서 .fastq.gz 뗀 것>_fastqc.html
            b=$(basename "$f"); b=${b%.fastq.gz}; b=${b%.fq.gz}
            [ -s "$STEP_DIR/$t/${b}_fastqc.html" ] || FILES+=("$f")
        done
    done

    if [ "${#ALL[@]}" -eq 0 ]; then
        log "  [$t] 건너뜀 — $SRC 에 맞는 파일이 없음 (${PATS[*]})"
        continue
    fi
    if [ "${#FILES[@]}" -eq 0 ]; then
        log "  [$t] 이미 완료 (${#ALL[@]}개)"
        continue
    fi

    mkdir -p "$STEP_DIR/$t"
    log "  [$t] ${#FILES[@]}/${#ALL[@]}개 처리 — $SRC"
    # FastQC 의 -t 는 "동시에 처리할 파일 수"다. 파일당 1 스레드이므로
    # JOBS x THREADS 를 그대로 주면 된다 (파일 수보다 크면 의미 없다).
    NT=$(( JOBS * THREADS )); [ "$NT" -gt "${#FILES[@]}" ] && NT=${#FILES[@]}
    run_nice fastqc -t "$NT" -o "$STEP_DIR/$t" --noextract "${FILES[@]}" \
        > "$LOG_DIR/$t.log" 2>&1 \
        || { echo "FAIL [$t] — $LOG_DIR/$t.log 확인" >&2; exit 1; }

    # 보고서가 실제로 생겼는지 확인한다. fastqc 는 입력을 못 찾아도
    # 종료코드 0 으로 끝나는 경우가 있어서, 개수를 세지 않으면 조용히 넘어간다.
    GOT=$(ls -1 "$STEP_DIR/$t"/*_fastqc.html 2>/dev/null | wc -l)
    [ "$GOT" -ge "${#FILES[@]}" ] \
        || { echo "ERROR: [$t] 보고서 $GOT개 < 기대 ${#FILES[@]}개 — $LOG_DIR/$t.log 확인" >&2; exit 1; }
    TOTAL=$(( TOTAL + ${#FILES[@]} ))
done

log "DONE — 새로 만든 보고서 ${TOTAL}개 -> $STEP_DIR"
for t in raw trimmed clean; do
    [ -d "$STEP_DIR/$t" ] && log "  $t: $(ls -1 "$STEP_DIR/$t"/*_fastqc.html 2>/dev/null | wc -l)개"
done
log "한 장으로 모으려면: bash 00_Shared/02_multiqc/02_multiqc.sh"

# ---- 이 단계가 실제로 쓴 버전·파라미터 기록 ----
{   print_versions
    echo "# fastqc     : $(fastqc --version 2>&1 | head -1)  ($(command -v fastqc))"
    echo "# 대상       : raw / trimmed / clean (있는 것만)"
} > "$STEP_DIR/VERSIONS.txt"
