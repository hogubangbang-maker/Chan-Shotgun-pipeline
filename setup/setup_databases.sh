#!/bin/bash
# =============================================================================
#  참조 데이터 준비 / 점검
#
#  이 파이프라인이 쓰는 DB 가 $DB_ROOT 에 다 있는지 확인하고, 없는 것은 만든다.
#  내려받는 양이 커서(UniRef90 만 수십 GB) 전부 자동으로 받지는 않는다 —
#  무엇이 없고 어떻게 받는지 정확히 알려주고, 만들 수 있는 것만 만든다.
#
#  사용법
#    bash setup/setup_databases.sh check              무엇이 있고 없는지만 본다
#    bash setup/setup_databases.sh vfdb               VFDB setB DIAMOND DB 를 만든다
#    bash setup/setup_databases.sh komap              KO 매핑을 받는다
#    bash setup/setup_databases.sh host <fa> <이름>   숙주 bowtie2 index 를 만든다
#    bash setup/setup_databases.sh all                check + vfdb + komap
#
#  숙주 index 예:
#    bash setup/setup_databases.sh host GCF_000001635_mouse.fna Mouse_GRCm39
#    → $DB_ROOT/Bowtie2_indexes/Mouse_GRCm39/Mouse_GRCm39.*.bt2
#    그 뒤 config.sh 에서:
#      export HOST_BT2_IDX=$DB_ROOT/Bowtie2_indexes/Mouse_GRCm39/Mouse_GRCm39
# =============================================================================
set -eo pipefail
SETUP_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
# config.sh 를 위로 올라가며 찾는다.
# 경로를 ../.. 처럼 세어서 지정하면 디렉터리를 한 겹 옮길 때마다 조용히 깨진다
# (이 저장소가 실제로 그 버그로 전 스크립트가 안 돌던 적이 있다).
_cfg=$SETUP_DIR; while [ "$_cfg" != / ] && [ ! -f "$_cfg/config.sh" ]; do _cfg=$(dirname "$_cfg"); done
[ -f "$_cfg/config.sh" ] || { echo "ERROR: config.sh 를 찾을 수 없습니다 ($SETUP_DIR=$$SETUP_DIR)" >&2; exit 1; }
# shellcheck disable=SC1091
source "$_cfg/config.sh"

CMD=${1:-check}

ok()   { printf '  \033[32m있음\033[0m   %-28s %s\n' "$1" "$2"; }
miss() { printf '  \033[31m없음\033[0m   %-28s %s\n' "$1" "$2"; }
note() { printf '         %s\n' "$1"; }

# -----------------------------------------------------------------------------
do_check () {
    echo "DB_ROOT = $DB_ROOT"
    echo
    echo "[필수]"
    if [ -f "$METAPHLAN_DB/$METAPHLAN_INDEX.pkl" ]; then
        ok "MetaPhlAn" "$METAPHLAN_INDEX"
    else
        miss "MetaPhlAn" "$METAPHLAN_DB/$METAPHLAN_INDEX.pkl"
        note "metaphlan --install --index $METAPHLAN_INDEX --bowtie2db $METAPHLAN_DB"
    fi

    if [ -d "$HUMANN_NUC_DB" ]; then ok "HUMAnN nuc" "$(basename "$HUMANN_NUC_DB")"
    else miss "HUMAnN nuc" "$HUMANN_NUC_DB"
         note "humann_databases --download chocophlan full \$DB_ROOT/HUMAnN_DB"; fi

    if [ -e "$HUMANN_PROT_DB" ]; then ok "HUMAnN protein" "$(basename "$HUMANN_PROT_DB")"
    else miss "HUMAnN protein" "$HUMANN_PROT_DB"
         note "humann_databases --download uniref uniref90_diamond \$DB_ROOT/HUMAnN_DB"; fi

    if [ -f "$CARD_DMND" ]; then ok "CARD (DIAMOND)" "$(basename "$CARD_DMND")"
    else miss "CARD (DIAMOND)" "$CARD_DMND"
         note "https://card.mcmaster.ca/download → protein_fasta_protein_homolog_model.fasta"
         note "diamond makedb --in protein_fasta_protein_homolog_model.fasta -d card_homolog"; fi

    if [ -f "$CARD_ARO_INDEX" ]; then ok "CARD aro_index" "$(basename "$CARD_ARO_INDEX")"
    else miss "CARD aro_index" "$CARD_ARO_INDEX  (CARD 압축파일에 같이 들어 있음)"; fi

    if [ -f "$VFDB_DMND" ]; then ok "VFDB (DIAMOND)" "$(basename "$VFDB_DMND")"
    else miss "VFDB (DIAMOND)" "$VFDB_DMND";  note "bash setup/setup_databases.sh vfdb"; fi

    if [ -f "$VFDB_FAA" ]; then ok "VFDB (annot faa)" "$(basename "$VFDB_FAA")"
    else miss "VFDB (annot faa)" "$VFDB_FAA"; note "bash setup/setup_databases.sh vfdb"; fi

    echo
    echo "[선택]"
    if [ -n "${HOST_BT2_IDX:-}" ]; then
        if [ -f "$HOST_BT2_IDX.rev.1.bt2" ] || [ -f "$HOST_BT2_IDX.rev.1.bt2l" ]; then
            ok "host index" "$(basename "$HOST_BT2_IDX")"
        else
            miss "host index" "$HOST_BT2_IDX"
            note "bash setup/setup_databases.sh host <genome.fa> <이름>"
        fi
    else
        note "숙주 index : HOST_BT2_IDX 가 비어 있음 → 04_host_removal 을 건너뜁니다"
        note "             (환경 시료면 정상. 숙주가 있으면 config.sh 에서 지정)"
    fi

    if [ -f "$KO_MAP" ]; then ok "KO map" "$(basename "$KO_MAP")"
    else miss "KO map" "$KO_MAP  (없으면 04 의 KO 변환만 건너뜀)"
         note "bash setup/setup_databases.sh komap"; fi

    echo
    echo "[사용 가능한 숙주 index]"
    if [ -d "$DB_ROOT/Bowtie2_indexes" ]; then
        find "$DB_ROOT/Bowtie2_indexes" -name '*.rev.1.bt2*' 2>/dev/null \
            | sed 's/\.rev\.1\.bt2l\?$//' | sort | sed 's/^/  /' || true
    else
        note "$DB_ROOT/Bowtie2_indexes 없음"
    fi
}

# -----------------------------------------------------------------------------
do_vfdb () {
    local dir; dir=$(dirname "$VFDB_DMND")
    mkdir -p "$dir"
    local gz=$dir/VFDB_setB_pro.fas.gz

    if [ ! -f "$gz" ]; then
        log "VFDB setB 내려받기"
        run_nice wget -q --show-progress -O "$gz.tmp" \
            "https://www.mgc.ac.cn/VFs/Down/VFDB_setB_pro.fas.gz" \
            && mv "$gz.tmp" "$gz" \
            || { rm -f "$gz.tmp"; echo "ERROR: 내려받기 실패. 수동으로 $gz 에 두세요" >&2; return 1; }
    else
        log "이미 있음: $gz"
    fi

    # 주석 파서가 헤더를 읽으므로 .faa 를 풀어서 남긴다.
    # VFDB 헤더에는 latin-1 문자가 섞여 있다 (저자명 등). 변환하지 않고 그대로 둔다 —
    # 07_percell.py 가 encoding='latin-1' 로 읽는다.
    if [ ! -s "$VFDB_FAA" ]; then
        log "압축 해제 -> $VFDB_FAA"
        zcat "$gz" > "$VFDB_FAA.tmp" && mv "$VFDB_FAA.tmp" "$VFDB_FAA"
    fi

    if [ ! -s "$VFDB_DMND" ]; then
        log "DIAMOND DB 만들기 -> $VFDB_DMND"
        activate_env "$ENV_DIAMOND"
        run_nice diamond makedb --in "$VFDB_FAA" -d "${VFDB_DMND%.dmnd}" --threads "$THREADS"
    fi

    log "완료: $(grep -c '^>' "$VFDB_FAA") 서열"
    log "주석 파싱 점검:"
    "$PY_PANDAS" -I - "$VFDB_FAA" <<'PY'
import re, sys
pat = re.compile(r"^>(\S+?)\(([^)]*)\) \(([^)]*)\) (.*?) \[(.*) \((VF\d+|PIG\d+)\) - (.*?) \((VFC\d+)\)\] \[(.*)\]$")
n = bad = 0
for line in open(sys.argv[1], encoding="latin-1"):
    if line.startswith(">"):
        n += 1
        if not pat.match(line.rstrip("\n")):
            bad += 1
print(f"  헤더 {n}개 중 해석 실패 {bad}개 ({100*bad/max(n,1):.2f}%)")
print("  실패분은 'Unparsed' 범주로 모입니다 — 몇 % 수준이면 정상입니다.")
PY
}

# -----------------------------------------------------------------------------
do_komap () {
    local dir; dir=$(dirname "$KO_MAP")
    mkdir -p "$dir"
    if [ -s "$KO_MAP" ]; then log "이미 있음: $KO_MAP"; return 0; fi

    # 이 서버 어딘가에 이미 받아 둔 사본이 있으면 그걸 쓴다 (2~3 GB 재다운로드 방지).
    # 직접 지정하려면: KO_MAP_SRC=/경로/map_ko_uniref90.txt.gz bash setup/... komap
    local src=${KO_MAP_SRC:-}
    if [ -z "$src" ]; then
        src=$(find "$DB_ROOT" "$HOME" -name 'map_ko_uniref90.txt.gz' \
                -not -path "$KO_MAP" 2>/dev/null | head -1)
    fi
    if [ -n "$src" ] && [ -s "$src" ]; then
        log "기존 사본을 복사합니다: $src"
        cp -p "$src" "$KO_MAP.tmp" && mv "$KO_MAP.tmp" "$KO_MAP"
        log "완료: $KO_MAP"
        return 0
    fi

    log "HUMAnN utility_mapping 내려받기 -> $dir  (2~3 GB)"
    activate_env "$ENV_HUMANN"
    run_nice humann_databases --download utility_mapping full "$(dirname "$dir")"
    [ -s "$KO_MAP" ] && log "완료: $KO_MAP" \
        || { echo "ERROR: 받은 뒤에도 $KO_MAP 이 없습니다. 경로를 확인하세요" >&2; return 1; }
}

# -----------------------------------------------------------------------------
do_host () {
    local fa=$2 name=$3
    [ -n "$fa" ] && [ -n "$name" ] \
        || { echo "사용법: bash setup/setup_databases.sh host <genome.fa> <이름>" >&2; return 1; }
    require_path "$fa" "숙주 유전체 FASTA"
    local out=$DB_ROOT/Bowtie2_indexes/$name
    mkdir -p "$out"
    activate_env "$ENV_BOWTIE2"
    log "bowtie2-build — 큰 유전체는 수십 분 걸립니다 (threads=$((JOBS*THREADS)))"
    run_nice bowtie2-build --threads "$((JOBS*THREADS))" "$fa" "$out/$name"
    echo
    log "완료. config.sh 에 다음을 넣으세요:"
    echo "  export HOST_BT2_IDX=\$DB_ROOT/Bowtie2_indexes/$name/$name"
}

# -----------------------------------------------------------------------------
case "$CMD" in
    check) do_check ;;
    vfdb)  do_vfdb ;;
    komap) do_komap ;;
    host)  do_host "$@" ;;
    all)   do_check; echo; do_vfdb; echo; do_komap ;;
    *) echo "사용법: bash setup/setup_databases.sh {check|vfdb|komap|host <fa> <이름>|all}" >&2; exit 1 ;;
esac
