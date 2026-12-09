#!/bin/bash
# 모든 스크립트가 source 하는 설정 파일 (경로는 실행 전에 export로 덮어쓸 수 있음)

# ---- Reference ----
export DB_ROOT=${DB_ROOT:-$HOME/shotgun_hc}
export HOST_BT2_IDX=${HOST_BT2_IDX:-$DB_ROOT/Bowtie2_indexes/Pig/Sscrofa11.1}   # bowtie2 index 접두사

# ---- Conda ----
export CONDA_BASE=${CONDA_BASE:-$HOME/miniconda3}   # conda info --base 로 확인
export ENV_BOWTIE2=${ENV_BOWTIE2:-bowtie2}          # bowtie2 + samtools

activate_env() {
    [ -n "$1" ] || { echo "activate_env: env name required" >&2; return 1; }
    source "$CONDA_BASE/etc/profile.d/conda.sh"
    conda activate "$1"
}
