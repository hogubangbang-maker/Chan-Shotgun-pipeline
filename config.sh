#!/bin/bash
# =============================================================================
#  Chan_Shotgun_pipeline — 공통 설정
#
#    1. 입력            과제마다 바꾼다
#    2. 자원            서버 사정에 맞춰 바꾼다
#    3. 분석 파라미터   바꾸면 결과가 바뀐다
#    4. 참조 데이터     서버에 한 번 맞춰 두면 끝
#    5. 소프트웨어      서버에 한 번 맞춰 두면 끝
#    6. 디렉터리·헬퍼   고칠 일 없다
#
#  파일을 고치지 않고 한 번만 바꿔 쓰려면 앞에 붙이면 된다:
#    JOBS=4 THREADS=16 bash 00_Shared/03_fastp/03_fastp.sh
#
#  전제: Illumina paired-end. single-end 는 지원하지 않는다.
# =============================================================================

REPO=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
export REPO
export LIB_DIR=$REPO/lib

# =============================================================================
#  1. 입력
# =============================================================================
# <SAMPLE><R1_SUF> / <SAMPLE><R2_SUF> 가 들어있는 디렉터리. 링크를 걸어도 된다.
export READS_DIR=${READS_DIR:-$REPO/input/reads}

# 접미사를 뗀 앞부분이 샘플명이 되고, 이후 모든 단계가 그 이름을 쓴다.
#   _R1.fastq.gz  |  _1.fastq.gz  |  _R1_001.fastq.gz (bcl2fastq 기본)
export R1_SUF=${R1_SUF:-_R1.fastq.gz}
export R2_SUF=${R2_SUF:-_R2.fastq.gz}

# =============================================================================
#  2. 자원
#     이 서버는 64코어·251GB 를 여럿이 같이 쓴다. nice 는 그대로 두는 게 좋다.
# =============================================================================
export JOBS=${JOBS:-6}          # 동시에 처리할 샘플 수 (총 코어 = JOBS x THREADS)
export THREADS=${THREADS:-5}    # 샘플당 thread
export NICE=${NICE:-15}         # 우선순위 양보 폭
export TASKSET=${TASKSET:-}     # 특정 코어에만 묶기. 예: "0-31". 비우면 안 묶는다

# 조립은 메모리를 많이 써서 따로 잡는다. ASM_JOBS x ASM_MEM_GB 가 서버 메모리 이하여야 한다.
export ASM_JOBS=${ASM_JOBS:-2}         # 동시에 조립할 샘플 수
export ASM_THREADS=${ASM_THREADS:-16}  # 샘플당 thread
export ASM_MEM_GB=${ASM_MEM_GB:-200}   # 샘플당 메모리 상한 (metaSPAdes --memory)
export ASM_TMP=${ASM_TMP:-}            # 빠른 디스크 경로. 비우면 출력 폴더 안에 만든다

# =============================================================================
#  3. 분석 파라미터 — 바꾸면 결과가 바뀐다. 과제 문서에 적어 둘 값들이다.
# =============================================================================
export MIN_LEN=${MIN_LEN:-50}             # fastp: 이보다 짧은 리드 제거
export BT2_OPTS=${BT2_OPTS:---sensitive}  # bowtie2 숙주 정렬 민감도
export MIN_CONTIG=${MIN_CONTIG:-1000}     # 조립 후 남길 최소 길이. MAG 까지 갈 거면 1500
export MC_NREADS=${MC_NREADS:-5000000}    # MicrobeCensus 가 볼 리드 수
export DMND_ID=${DMND_ID:-80}             # DIAMOND --id      최소 identity (%)
export DMND_EVALUE=${DMND_EVALUE:-1e-7}   # DIAMOND --evalue
export DMND_BLOCK=${DMND_BLOCK:-4}        # DIAMOND -b        메모리 약 6배 GB
export MIN_AA=${MIN_AA:-25}               # 집계 시 최소 정렬 길이 (aa)

# ARG 집계에서 뺄 ARO (공백 구분, 비우면 제외 없음).
# 기본 4개는 일반 대사·구조 단백질에 가까워 장내 시료에서 총량을 지배한다.
export EXCLUDE_ARO=${EXCLUDE_ARO:-"ARO:3004480 ARO:3003785 ARO:3003730 ARO:3000501"}

# =============================================================================
#  4. 참조 데이터 — 없는 건 setup/setup_databases.sh 가 받아서 만든다
# =============================================================================
export DB_ROOT=${DB_ROOT:-/home/cbnu/DB}

# 숙주 유전체 — bowtie2 index 접두사. 비우면 숙주 제거를 건너뛴다 (환경 시료 등).
#   돼지  : $DB_ROOT/Bowtie2_indexes/Pig/Sscrofa11.1
#   사람  : $DB_ROOT/Bowtie2_indexes/Human/GRCh38_noalt_decoy_as
#   그 외 : bash setup/setup_databases.sh host <genome.fa> <이름>
export HOST_BT2_IDX=${HOST_BT2_IDX:-}

# MetaPhlAn — 이 둘은 바꾸지 말 것. HUMAnN 3.9 가 vJun23_202307 을 전제하고,
# 다른 DB 로 만든 프로필은 SGB 일부가 경고 없이 빠진다 (README 참고).
# INDEX 를 "latest" 로 두면 MetaPhlAn 이 DB 를 새로 받아 와 결과가 조용히 바뀐다.
export METAPHLAN_DB=${METAPHLAN_DB:-$DB_ROOT/CHOCOPhlAnSGB_mpa_vJun23_202307}
export METAPHLAN_INDEX=${METAPHLAN_INDEX:-mpa_vJun23_CHOCOPhlAnSGB_202307}

# HUMAnN — 비우면 HUMAnN 설치 기본 경로의 DB 를 쓴다.
export HUMANN_NUC_DB=${HUMANN_NUC_DB:-$DB_ROOT/HUMAnN_DB/chocophlan201901}
export HUMANN_PROT_DB=${HUMANN_PROT_DB:-$DB_ROOT/HUMAnN_DB/uniref}
export KO_MAP=${KO_MAP:-$DB_ROOT/HUMAnN_DB/utility_mapping/map_ko_uniref90.txt.gz}

# CARD — ARG
export CARD_DMND=${CARD_DMND:-$DB_ROOT/CARD/card_v4.0.2_homolog.dmnd}
export CARD_ARO_INDEX=${CARD_ARO_INDEX:-$DB_ROOT/CARD/aro_index.tsv}

# VFDB — VF. setB(full) 를 쓴다. .dmnd 는 검색용, .faa 는 주석용이라 둘 다 필요하다.
export VFDB_DMND=${VFDB_DMND:-$DB_ROOT/VFDB_20261009/VFDB_setB.dmnd}
export VFDB_FAA=${VFDB_FAA:-$DB_ROOT/VFDB_20261009/VFDB_setB.faa}

# =============================================================================
#  5. 소프트웨어 — conda env 이름
# =============================================================================
export CONDA_BASE=${CONDA_BASE:-/home/cbnu/miniconda3}
export ENV_FASTQC=${ENV_FASTQC:-fastqc}
export ENV_MULTIQC=${ENV_MULTIQC:-multiqc}
export ENV_FASTP=${ENV_FASTP:-fastp}
export ENV_BOWTIE2=${ENV_BOWTIE2:-bowtie2}            # bowtie2 + samtools
export ENV_METAPHLAN=${ENV_METAPHLAN:-metaphlan41}    # MetaPhlAn 4.1.1
export ENV_HUMANN=${ENV_HUMANN:-humann}               # HUMAnN 3.9
export ENV_DIAMOND=${ENV_DIAMOND:-dbcan}              # DIAMOND
export ENV_MC=${ENV_MC:-microbecensus}
export ENV_SPADES=${ENV_SPADES:-spades43}             # metaSPAdes
export ENV_QUAST=${ENV_QUAST:-quast}

# 집계용 python. pandas 만 있으면 되고, 전용 env 를 새로 만들 필요는 없다.
export PY_PANDAS=${PY_PANDAS:-$CONDA_BASE/envs/metaphlan42/bin/python}

activate_env() {
    [ -n "$1" ] || { echo "activate_env: env 이름이 필요합니다" >&2; return 1; }
    # shellcheck disable=SC1091
    source "$CONDA_BASE/etc/profile.d/conda.sh"
    conda activate "$1" || { echo "ERROR: conda env 없음: $1" >&2; return 1; }
}

# =============================================================================
#  6. 단계별 디렉터리
#     각 단계는 자기 출력을 자기 디렉터리에 쓰고, 앞 단계 디렉터리에서 입력을 읽는다.
# =============================================================================
export D_SHARED=$REPO/00_Shared         # 어느 갈래로 가든 거치는 전처리·QC
export D_READ=$REPO/01_Read_based       # 리드를 그대로 쓰는 분석
export D_ASMB=$REPO/02_Assembly_based   # 컨티그를 만들고 그걸 쓰는 분석

export D_FASTQC=$D_SHARED/01_fastqc
export D_MULTIQC=$D_SHARED/02_multiqc
export D_FASTP=$D_SHARED/03_fastp
export D_HOST=$D_SHARED/04_host_removal
export D_SUMMARY=$D_SHARED/99_summary

export D_MPA=$D_READ/01_metaphlan
export D_HUMANN=$D_READ/02_humann
export D_MERGE=$D_READ/03_merge
export D_ARG=$D_READ/04_CARD_ARG
export D_VF=$D_READ/05_VFDB_VF
export D_MC=$D_READ/06_microbecensus
export D_PERCELL=$D_READ/07_percell

export D_ASM=$D_ASMB/01_assembly        # metaSPAdes. 컨티그는 $D_ASM/contigs
export D_QUAST=$D_ASMB/02_Quast

# 02_Assembly_based 예약 번호 (아직 스크립트 없음)
#   03_dbcan    CAZyme                        07_MAG      metabat2 semibin dastool checkm2 gtdbtk drep
#   04_mapping  리드 되맞춤 → BAM·depth        08_genomad  plasmid·virus 분류
#   05_CARD_ARG 컨티그 수준 ARG                09_Plasmid  08 의 plasmid — mob_suite plasmidfinder
#   06_VFDB_VF  컨티그 수준 VF                 10_Virus    08 의 virus — checkv votu iphop

# =============================================================================
#  헬퍼
# =============================================================================

# nice (+taskset) 를 붙여서 실행
run_nice() {
    if [ -n "$TASKSET" ]; then
        nice -n "$NICE" taskset -c "$TASKSET" "$@"
    else
        nice -n "$NICE" "$@"
    fi
}
export -f run_nice

# 타임스탬프 로그
log() { echo "[$(date '+%F %T')] $*"; }
export -f log

# 필수 파일·디렉터리 확인 — 없으면 바로 멈춘다
require_path() {
    local p=$1 what=${2:-경로}
    [ -e "$p" ] || { echo "ERROR: $what 없음: $p" >&2; return 1; }
}

# 샘플 목록 — 주어진 디렉터리에서 접미사를 떼어 샘플명만 뽑는다
sample_list() {
    local dir=$1 suf=$2 f s
    shopt -s nullglob
    for f in "$dir"/*"$suf"; do
        s=$(basename "$f" "$suf")
        echo "$s"
    done
    shopt -u nullglob
}

# VERSIONS.txt 머리글
print_versions() {
    echo "# ---- 실행 환경 ($(date '+%F %T')) ----"
    echo "# host        : $(hostname), $(nproc) cores"
    echo "# reads       : $READS_DIR  ($R1_SUF / $R2_SUF)"
    echo "# host genome : ${HOST_BT2_IDX:-(숙주 제거 건너뜀)}"
}
