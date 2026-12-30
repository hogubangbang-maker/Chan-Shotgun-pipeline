#!/bin/bash
# =============================================================================
#  lib/diamond_reads.sh — 04_CARD_ARG 와 05_VFDB_VF 가 함께 쓰는 DIAMOND 실행부
#
#  두 단계는 DB 만 다르고 명령은 같다. 한 군데서 고치면 양쪽에 반영되도록 뺀다.
#  source 해서 diamond_screen_reads 를 호출한다.
#
#  리드(번역) → 단백질 DB blastx. R1, R2 를 따로 돌린다.
#  --max-target-seqs 1 로 리드당 최고 hit 하나만 받고, 집계 단계(07_percell)에서
#  다시 bitscore 최고 1개로 거른다 (R1/R2 를 합칠 때 중복 제거).
#
#  outfmt 6 열 순서는 07_percell 이 그대로 전제한다. 바꾸면 양쪽을 같이 고칠 것:
#    qseqid sseqid pident length evalue bitscore slen
# =============================================================================

# diamond_screen_reads <DB> <OUT_DIR> <LOG_DIR> <TAG>
#   입력은 $D_HOST/fastq/<S>_clean_R{1,2}.fastq.gz
#   출력은 <OUT_DIR>/<S>_R{1,2}.tsv, <OUT_DIR>/<S>.nreads, <OUT_DIR>/<S>.done
diamond_screen_reads () {
    local DB=$1 OUT_DIR=$2 LOG_DIR=$3 TAG=$4

    require_path "$DB" "$TAG DIAMOND DB" || return 1
    local IN_DIR=$D_HOST/fastq
    require_path "$IN_DIR" "04_host_removal 출력" || return 1

    mkdir -p "$OUT_DIR" "$LOG_DIR"
    export DB OUT_DIR LOG_DIR TAG IN_DIR
    export DMND_ID DMND_EVALUE DMND_BLOCK THREADS NICE TASKSET

    activate_env "$ENV_DIAMOND" || return 1

    mapfile -t SAMPLES < <(sample_list "$IN_DIR" "_clean_R1.fastq.gz" | sort -V)
    [ "${#SAMPLES[@]}" -gt 0 ] || { echo "ERROR: $IN_DIR 에 clean 리드가 없습니다" >&2; return 1; }

    log "START $TAG — ${#SAMPLES[@]} samples, JOBS=$JOBS THREADS=$THREADS, nice=$NICE"
    log "DB: $DB"
    log "필터: --id $DMND_ID --evalue $DMND_EVALUE -b $DMND_BLOCK --max-target-seqs 1"

    run_one () {
        local s=$1
        # .done 이 있으면 R1·R2 둘 다 정상 종료한 것이다 (빈 결과도 정상일 수 있어
        # 파일 크기로 판정하지 않는다 — ARG 가 하나도 없는 샘플이 있다)
        [ -f "$OUT_DIR/$s.done" ] && { echo "$s already done"; return 0; }

        local r
        for r in 1 2; do
            local q=$IN_DIR/${s}_clean_R${r}.fastq.gz
            [ -f "$q" ] || { echo "$s FAIL: $q 없음"; return 1; }
            if ! run_nice diamond blastx -d "$DB" -q "$q" -o "$OUT_DIR/${s}_R${r}.tsv.tmp" \
                    -p "$THREADS" -b "$DMND_BLOCK" \
                    --id "$DMND_ID" --evalue "$DMND_EVALUE" --max-target-seqs 1 \
                    --outfmt 6 qseqid sseqid pident length evalue bitscore slen \
                    > "$LOG_DIR/${s}_R${r}.log" 2>&1
            then
                rm -f "$OUT_DIR/${s}_R${r}.tsv.tmp"
                echo "$s FAIL (R$r, log: $LOG_DIR/${s}_R${r}.log)"
                return 1
            fi
            mv "$OUT_DIR/${s}_R${r}.tsv.tmp" "$OUT_DIR/${s}_R${r}.tsv"
        done

        # 리드쌍 수 — RPKM·copies/cell 의 분모로 쓴다
        if [ ! -s "$OUT_DIR/$s.nreads" ]; then
            zcat "$IN_DIR/${s}_clean_R1.fastq.gz" | awk 'END{print int(NR/4)}' > "$OUT_DIR/$s.nreads"
        fi
        : > "$OUT_DIR/$s.done"
        echo "$s done"
    }
    export -f run_one

    printf '%s\0' "${SAMPLES[@]}" \
        | xargs -0 -P "$JOBS" -n 1 bash -c 'run_one "$1"' _ \
        | tee "$LOG_DIR/run.out" || true

    local NDONE
    NDONE=$(ls -1 "$OUT_DIR"/*.done 2>/dev/null | wc -l)
    log "DONE $TAG — ${NDONE}/${#SAMPLES[@]} samples -> $OUT_DIR"
    [ "$NDONE" -eq "${#SAMPLES[@]}" ] || log "주의: 끝나지 않은 샘플이 있습니다. $LOG_DIR/run.out 확인"
}
