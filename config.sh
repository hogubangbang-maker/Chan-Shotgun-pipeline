#!/bin/bash
# =============================================================================
#  Chan_Shotgun_pipeline — 공통 설정
#
#  이건 특정 과제용 스크립트가 아니라 프로토콜이다. 어떤 Illumina paired-end
#  샷건 메타게놈 데이터에도 돌아가야 한다. 그래서 과제마다 달라지는 것은 전부
#  이 파일의 변수로 빼 두었다. 스크립트 본문은 건드릴 일이 없다.
#
#  과제마다 보통 바꾸는 것 — 이 네 가지면 대개 끝난다:
#    READS_DIR     원시 fastq 위치
#    R1_SUF/R2_SUF 파일명 규칙
#    HOST_BT2_IDX  숙주 유전체 (없으면 비운다 → 숙주 제거를 건너뛴다)
#    JOBS/THREADS  쓸 코어 수
#
#  값은 실행 전에 export 로 덮어쓸 수 있다:
#    JOBS=4 THREADS=16 bash 00_Shared/03_fastp/03_fastp.sh
#
#  구조: 큰 갈래(00_Shared / 01_Read_based / 02_Assembly_based) 아래에 단계마다
#  디렉터리 하나. 스크립트도 출력도 그 디렉터리 안에 들어간다. 한 단계에서
#  도구를 골라 쓰는 경우(조립)만 디렉터리 안에 도구별 스크립트를 둔다.
#
#  전제: Illumina paired-end. single-end 는 지원하지 않는다
#        (HUMAnN 은 어차피 합쳐 넣지만, 00~02 와 05~07 이 R1/R2 쌍을 전제한다).
# =============================================================================

# ---- 저장소 루트 (이 파일이 있는 곳) ----------------------------------------
# config.sh 가 스스로 위치를 안다. 단계 스크립트는 REPO 를 계산할 필요가 없다.
REPO=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
export REPO

# ---- 공용 라이브러리 ---------------------------------------------------------
export LIB_DIR=$REPO/lib

# ---- 단계별 디렉터리 ---------------------------------------------------------
# 각 단계는 자기 출력을 자기 디렉터리에 쓰고, 앞 단계 디렉터리에서 입력을 읽는다.
# 단계 번호를 바꾸더라도 스크립트 본문은 이 변수만 쓰므로 여기만 고치면 된다.
#
# 큰 갈래가 위, 그 안에 단계가 들어간다:
#
#   00_Shared/          어느 갈래로 가든 반드시 거치는 전처리·QC
#   01_Read_based/      리드를 그대로 쓰는 분석 (조립 안 함)
#   02_Assembly_based/  컨티그를 만들고 그걸 쓰는 분석 — 갈래가 여럿이다
#
# 갈래가 늘어나는 건 02 쪽이다. MAG·plasmid·virus 는 조립의 **형제가 아니라
# 컨티그의 소비자**이므로 02 안의 단계로 들어간다. 번호는 아래에 미리 잡아
# 두었고, 디렉터리는 그 단계의 스크립트가 생길 때 만든다 (빈 폴더는 안 만든다).
export D_SHARED=$REPO/00_Shared
export D_READ=$REPO/01_Read_based
export D_ASMB=$REPO/02_Assembly_based

# -- 00_Shared --
export D_FASTQC=$D_SHARED/01_fastqc
export D_MULTIQC=$D_SHARED/02_multiqc
export D_FASTP=$D_SHARED/03_fastp
export D_HOST=$D_SHARED/04_host_removal
export D_SUMMARY=$D_SHARED/99_summary

# -- 01_Read_based --
export D_MPA=$D_READ/01_metaphlan
export D_HUMANN=$D_READ/02_humann
export D_MERGE=$D_READ/03_merge
export D_ARG=$D_READ/04_CARD_ARG
export D_VF=$D_READ/05_VFDB_VF
export D_MC=$D_READ/06_microbecensus
export D_PERCELL=$D_READ/07_percell

# -- 02_Assembly_based --
export D_ASM=$D_ASMB/01_assembly        # metaspades.sh / megahit.sh
export D_QUAST=$D_ASMB/02_Quast

# -- 02_Assembly_based 예약 번호 (아직 스크립트 없음) --
#    03_dbcan      CAZyme — run_dbcan.sh (컨티그를 직접 받는다, prodigal 불필요)
#    04_mapping    리드를 컨티그에 되맞춤 → BAM·depth.
#                  **여기가 조립 갈래의 공용 길목이다.** MAG binning 의 depth,
#                  plasmid·virus 의 존재비, 컨티그 수준 ARG/VF 정량이 전부 같은
#                  BAM 을 쓴다. 샘플당 수십 GB 라 갈래마다 다시 만들면 안 된다.
#    05_CARD_ARG   컨티그 수준 ARG — rgi.sh (리드 수준은 01_Read_based/04)
#    06_VFDB_VF    컨티그 수준 VF
#    07_MAG        metabat2.sh semibin.sh dastool.sh checkm2.sh gtdbtk.sh drep.sh
#    08_genomad    geNomad — plasmid 와 virus 를 **한 번에** 분류해 낸다.
#                  그래서 09/10 에 각각 두지 않고 앞에 한 단계로 뺐다. 갈래마다
#                  따로 두면 같은 geNomad 를 두 번 돌리거나 남의 디렉터리를
#                  읽어야 한다.
#    09_Plasmid    08 의 plasmid 서열을 받아서 — mob_suite.sh plasmidfinder.sh
#    10_Virus      08 의 virus 서열을 받아서 — checkv.sh votu.sh iphop.sh
#
# 번호가 다 차면 그 자리에 디렉터리를 만들고 여기에 D_* 를 추가하면 된다.
# export D_DBCAN=$D_ASMB/03_dbcan
# export D_MAP=$D_ASMB/04_mapping
# ...

# =============================================================================
#  1. 입력
# =============================================================================
# <SAMPLE><R1_SUF> / <SAMPLE><R2_SUF> 가 들어있는 디렉터리.
# 심볼릭 링크를 걸어도 된다:  ln -s /path/to/fastq $REPO/input/reads
export READS_DIR=${READS_DIR:-$REPO/input/reads}

# 파일명 규칙. 샘플명은 접미사를 뗀 부분이고, 이후 모든 단계가 그 이름을 쓴다.
#   _R1.fastq.gz / _R2.fastq.gz   (기본)
#   _1.fastq.gz  / _2.fastq.gz
#   _R1_001.fastq.gz / _R2_001.fastq.gz   (bcl2fastq 기본 출력)
export R1_SUF=${R1_SUF:-_R1.fastq.gz}
export R2_SUF=${R2_SUF:-_R2.fastq.gz}

# =============================================================================
#  2. 자원 — 공유 서버 예절
# =============================================================================
# 총 사용 코어 = JOBS x THREADS. 이 서버는 64코어이고 여럿이 같이 쓴다.
# nice 를 걸지 않으면 남의 작업을 밀어낸다.
export NICE=${NICE:-15}
export JOBS=${JOBS:-6}          # 동시에 처리할 샘플 수
export THREADS=${THREADS:-5}    # 샘플당 thread
# 특정 코어에만 묶고 싶으면: export TASKSET="0-31"   (비우면 묶지 않음)
export TASKSET=${TASKSET:-}

# =============================================================================
#  3. 소프트웨어 (conda env 이름)
# =============================================================================
export CONDA_BASE=${CONDA_BASE:-/home/cbnu/miniconda3}
export ENV_FASTP=${ENV_FASTP:-fastp}                  # fastp
export ENV_BOWTIE2=${ENV_BOWTIE2:-bowtie2}            # bowtie2 + samtools
export ENV_METAPHLAN=${ENV_METAPHLAN:-metaphlan41}    # MetaPhlAn 4.x (아래 DB 주석 참고)
export ENV_HUMANN=${ENV_HUMANN:-humann}               # HUMAnN 3.x
export ENV_DIAMOND=${ENV_DIAMOND:-dbcan}              # DIAMOND
export ENV_MC=${ENV_MC:-microbecensus}                # MicrobeCensus
export ENV_FASTQC=${ENV_FASTQC:-fastqc}               # FastQC
export ENV_MULTIQC=${ENV_MULTIQC:-multiqc}            # MultiQC
export ENV_SPADES=${ENV_SPADES:-spades43}             # SPAdes (metaSPAdes)
export ENV_MEGAHIT=${ENV_MEGAHIT:-megahit}            # MEGAHIT
export ENV_QUAST=${ENV_QUAST:-quast}                  # QUAST

# 집계용 python (pandas 필요). 전용 env 를 만들 필요는 없고, 있는 걸 가리키면 된다.
export PY_PANDAS=${PY_PANDAS:-$CONDA_BASE/envs/metaphlan42/bin/python}

activate_env() {
    [ -n "$1" ] || { echo "activate_env: env 이름이 필요합니다" >&2; return 1; }
    # shellcheck disable=SC1091
    source "$CONDA_BASE/etc/profile.d/conda.sh"
    conda activate "$1" || { echo "ERROR: conda env 없음: $1" >&2; return 1; }
}

# =============================================================================
#  4. 참조 데이터
#     없으면 setup/setup_databases.sh 가 받아서 만든다.
# =============================================================================
export DB_ROOT=${DB_ROOT:-/home/cbnu/DB}

# ---- 숙주 유전체 -------------------------------------------------------------
# bowtie2 index 접두사. 과제마다 바뀌는 대표적인 값이다.
#   돼지   : $DB_ROOT/Bowtie2_indexes/Pig/Sscrofa11.1
#   사람   : $DB_ROOT/Bowtie2_indexes/Human/GRCh38_noalt_decoy_as
#   그 외  : setup/setup_databases.sh host <genome.fa> <이름> 으로 만든다
#
# **비워 두면 숙주 제거를 건너뛴다.** 환경 시료처럼 숙주가 없는 데이터용이다.
# 그때 04_host_removal 은 03_fastp 결과를 그대로 다음 단계 이름으로 넘긴다.
export HOST_BT2_IDX=${HOST_BT2_IDX:-}

# ---- MetaPhlAn DB: 버전을 HUMAnN 에 맞춰야 한다 (중요) ------------------------
# HUMAnN 3.9 는 SGB→종 매핑표를 패키지 안에 박아서 들고 있다:
#   humann/data/misc/humann3_sgb_map.Jun23.tsv   (12,020 SGB, 2024-03 고정)
# 즉 HUMAnN 3.9 는 vJun23_202307 DB 를 전제한다. 더 새 DB 로 만든 프로필을
# --taxonomic-profile 로 넣으면 맵에 없는 SGB 가 pangenome 선별에서 조용히 빠진다.
#
# 돼지 장내 시료 200개(vJan26_202605 프로필)로 측정한 실제 손실:
#   검출 SGB 1,278종 중 965종(75.5%)이 Jun23 맵에 없음 → 상대존재비 29.1% 가 빠짐
# 시료 종류에 따라 비율은 달라지지만 방향은 같다. 02_humann 이 실행 전에 이
# 비율을 직접 세어서 5% 를 넘으면 경고한다.
#
# 그래서 이 프로토콜의 기본은 **서로 맞는 한 세트**로 고정한다:
#
#     MetaPhlAn 4.1.1  +  vJun23_202307  +  HUMAnN 3.9 (Jun23 맵)
#
# 세 가지가 같은 시점의 SGB 체계를 쓰므로 어긋남이 없다. MetaPhlAn 4.2/4.3 이
# 나와 있지만, HUMAnN 이 3.9 에 머무르는 한 올려서 얻는 것보다 잃는 게 크다.
# (4.3 은 2026-11 판. HUMAnN 4 는 아직 alpha 라 안정판이 없다.)
#
# [선택] 분류 결과의 최신성이 더 중요하면 아래처럼 바꾼다. 단 그때는 위 손실을
#   감수하거나, 01_metaphlan 을 두 DB 로 두 번 돌려 분류용/HUMAnN입력용을 나눠야 한다.
#     export METAPHLAN_DB=$DB_ROOT/chocophlanSGB_vjan26_DB
#     export METAPHLAN_INDEX=mpa_vJan26_CHOCOPhlAnSGB_202605
#     export ENV_METAPHLAN=metaphlan42
#   (참고: vJan26 의 .pkl 자체는 4.1.1 로도 열린다 — 키 구조가 같다. 막히는 건
#    pkl 포맷이 아니라 HUMAnN 쪽 매핑표다.)
export METAPHLAN_DB=${METAPHLAN_DB:-$DB_ROOT/CHOCOPhlAnSGB_mpa_vJun23_202307}
# 반드시 index 이름을 박아 둔다. "latest" 로 두면 MetaPhlAn 이 온라인 확인 후
# DB 를 내려받아 결과가 조용히 바뀐다 — 재현성이 깨지는 가장 흔한 경로다.
export METAPHLAN_INDEX=${METAPHLAN_INDEX:-mpa_vJun23_CHOCOPhlAnSGB_202307}

# ---- HUMAnN ------------------------------------------------------------------
# 비워 두면 HUMAnN 설치 기본 경로의 DB 를 쓴다.
export HUMANN_NUC_DB=${HUMANN_NUC_DB:-$DB_ROOT/HUMAnN_DB/chocophlan201901}
export HUMANN_PROT_DB=${HUMANN_PROT_DB:-$DB_ROOT/HUMAnN_DB/uniref}
# UniRef90 → KO 재집계용 매핑 (01_Read_based/03_merge). 없으면 KO 변환만 건너뛴다.
export KO_MAP=${KO_MAP:-$DB_ROOT/HUMAnN_DB/utility_mapping/map_ko_uniref90.txt.gz}

# ---- ARG (CARD) --------------------------------------------------------------
export CARD_DMND=${CARD_DMND:-$DB_ROOT/CARD/card_v4.0.2_homolog.dmnd}
export CARD_ARO_INDEX=${CARD_ARO_INDEX:-$DB_ROOT/CARD/aro_index.tsv}

# 집계에서 제외할 ARO. 공백으로 구분한다. 비우면 아무것도 빼지 않는다.
# 기본 4개는 내성 결정인자라기보다 일반 대사·구조 단백질에 가까워, 장내
# 메타게놈에서 거의 모든 샘플에 높게 잡히고 총량을 지배해 버린다.
# [선택] 시료 종류가 다르면 적절한 목록도 달라질 수 있다. 바꾸려면 여기만 고친다.
export EXCLUDE_ARO=${EXCLUDE_ARO:-"ARO:3004480 ARO:3003785 ARO:3003730 ARO:3000501"}

# ---- VF (VFDB) ---------------------------------------------------------------
# setB(full dataset)를 쓴다. setA(core)는 실험 검증된 핵심 VF 만 담고 있어
# 상재균의 VF 를 대부분 놓친다.
# 주석(01_Read_based/07_percell)은 .dmnd 가 아니라 .faa 헤더를 읽으므로 둘 다 필요하다.
export VFDB_DMND=${VFDB_DMND:-$DB_ROOT/VFDB_20261009/VFDB_setB.dmnd}
export VFDB_FAA=${VFDB_FAA:-$DB_ROOT/VFDB_20261009/VFDB_setB.faa}

# ---- MicrobeCensus -----------------------------------------------------------
export MC_NREADS=${MC_NREADS:-5000000}   # 평균 유전체 크기 추정에 쓸 리드 수

# =============================================================================
#  5. 분석 파라미터
#     바꾸면 결과가 바뀐다. 과제 문서에 기록할 값들이다.
# =============================================================================
export MIN_LEN=${MIN_LEN:-50}            # fastp: 이보다 짧은 리드 제거
export BT2_OPTS=${BT2_OPTS:---sensitive} # bowtie2 숙주 정렬 민감도
export DMND_ID=${DMND_ID:-80}            # DIAMOND --id   최소 identity (%)
export DMND_EVALUE=${DMND_EVALUE:-1e-7}  # DIAMOND --evalue
export DMND_BLOCK=${DMND_BLOCK:-4}       # DIAMOND -b     block size (메모리 ~6x GB)
export MIN_AA=${MIN_AA:-25}              # 집계 시 최소 정렬 길이 (aa)

# ---- 어셈블리 (02_Assembly_based/01_assembly) --------------------------------
# 조립기는 스크립트가 따로 있다. 직접 돌릴 거면 원하는 쪽을 실행하면 된다:
#    bash 02_Assembly_based/01_assembly/metaspades.sh
#    bash 02_Assembly_based/01_assembly/megahit.sh
#
# 아래 값은 **run_all.sh 가 어느 쪽을 부를지만** 정한다. 02_Quast 는 이 값을
# 보지 않고 실제로 컨티그가 있는 조립기를 알아서 찾는다 (설정과 실제가 어긋나
# 엉뚱한 걸 비교하는 일이 없게).
#   metaspades : 정확도·컨티그 연속성이 높다. 느리고 메모리를 많이 쓴다
#                (샘플당 수백 GB·수 시간이 드는 경우가 흔하다). MAG 까지 갈 거면 이쪽
#   megahit    : 빠르고 가볍다. 깊은 시료나 메모리가 빠듯할 때
#   both       : 둘 다 돌려 비교한다 (02_Quast 가 나란히 보여준다)
export ASSEMBLER=${ASSEMBLER:-metaspades}

# 조립에 넣을 최소 컨티그 길이. 짧은 조각은 하류 분석에서 잡음이 된다.
# MAG binning 까지 갈 거면 1500 이 흔한 선택이고, 유전자 예측만이면 1000 이면 된다.
export MIN_CONTIG=${MIN_CONTIG:-1000}

# 조립은 샘플 하나가 코어·메모리를 많이 먹으므로 별도 설정을 둔다.
# metaSPAdes 는 --memory 가 GB 단위 상한이고, 넘으면 스스로 멈춘다.
export ASM_JOBS=${ASM_JOBS:-2}           # 동시에 조립할 샘플 수
export ASM_THREADS=${ASM_THREADS:-16}    # 샘플당 thread
export ASM_MEM_GB=${ASM_MEM_GB:-200}     # 샘플당 메모리 상한 (metaSPAdes --memory)
# metaSPAdes 는 임시파일을 많이 쓴다. 빠른 디스크를 가리키면 크게 빨라진다.
export ASM_TMP=${ASM_TMP:-}              # 비우면 각 샘플 출력 폴더 안에 만든다

# =============================================================================
#  공통 헬퍼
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

# 필수 파일/디렉터리 확인 — 없으면 바로 멈춘다 (반쯤 돌다 죽는 것보다 낫다)
require_path() {
    local p=$1 what=${2:-경로}
    [ -e "$p" ] || { echo "ERROR: $what 없음: $p" >&2; return 1; }
}

# 샘플 목록: 주어진 디렉터리에서 접미사를 떼어 샘플명만 뽑는다
sample_list() {
    local dir=$1 suf=$2 f s
    shopt -s nullglob
    for f in "$dir"/*"$suf"; do
        s=$(basename "$f" "$suf")
        echo "$s"
    done
    shopt -u nullglob
}

# 재현용 기록 머리글
print_versions() {
    echo "# ---- 실행 환경 ($(date '+%F %T')) ----"
    echo "# host        : $(hostname), $(nproc) cores"
    echo "# reads       : $READS_DIR  ($R1_SUF / $R2_SUF)"
    echo "# host genome : ${HOST_BT2_IDX:-(숙주 제거 건너뜀)}"
}
