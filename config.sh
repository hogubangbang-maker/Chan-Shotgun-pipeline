#!/bin/bash
# 모든 스크립트가 source 하는 설정 파일 (경로는 실행 전에 export로 덮어쓸 수 있음)

# ---- Reference ----
export DB_ROOT=${DB_ROOT:-$HOME/DB/}
export HOST_BT2_IDX=${HOST_BT2_IDX:-$DB_ROOT/Bowtie2_indexes/Pig/Sscrofa11.1}   # bowtie2 index 접두사

# HUMAnN: 비워두면 HUMAnN 기본 DB 사용 (MetaPhlAn은 HUMAnN이 내부 실행)
export HUMANN_NUC_DB=${HUMANN_NUC_DB:-}     # ChocoPhlAn 경로
export HUMANN_PROT_DB=${HUMANN_PROT_DB:-}   # UniRef 경로

# MetaPhlAn 단독 실행(03_metaphlan.sh, taxonomy용) — 별도 환경/DB
export METAPHLAN_DB=${METAPHLAN_DB:-$DB_ROOT/CHOCOPhlAnSGB_mpa_vJun23_202307}
export METAPHLAN_INDEX=${METAPHLAN_INDEX:-latest}   # 예: mpa_vJan25_CHOCOPhlAnSGB_202503

# ---- Conda ----
export CONDA_BASE=${CONDA_BASE:-$HOME/miniconda3}   # conda info --base 로 확인
export ENV_BOWTIE2=${ENV_BOWTIE2:-bowtie2}          # bowtie2 + samtools
export ENV_METAPHLAN=${ENV_METAPHLAN:-metaphlan41}
export ENV_HUMANN=${ENV_HUMANN:-humann}             # humann (내부 metaphlan 포함)

activate_env() {
    [ -n "$1" ] || { echo "activate_env: env name required" >&2; return 1; }
    source "$CONDA_BASE/etc/profile.d/conda.sh"
    conda activate "$1"
}
