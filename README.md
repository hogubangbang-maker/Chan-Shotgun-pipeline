# Chan_Shotgun_pipeline

Illumina paired-end 샷건 메타게놈 분석 **프로토콜**. 특정 과제용이 아니라, 어떤 샷건 데이터에도
돌아가도록 만든 것이다. 돼지든 사람이든 쥐든, 숙주가 아예 없는 환경 시료든 상관없다.

군을 나누고 통계를 내고 그림을 그리는 건 이 저장소의 일이 아니다. 여기까지가 **공통 분석**이고,
그 다음은 과제마다 설계가 다르다. `99_summary` 는 "모든 샘플이 모든 단계를 통과했는가"만 본다.

---

## 목차

| | |
|---|---|
| [빠른 시작](#빠른-시작) | 리드 위치만 주고 돌리기 |
| [구조](#구조) | 왜 이렇게 나눴나 |
| [단계](#단계) | 각 단계가 뭘 하나 (예약 번호 포함) |
| [데이터 흐름](#데이터-흐름) | 어느 단계가 어느 출력을 읽나 |
| [실행](#실행) | `run_all.sh` 쓰는 법 |
| [새 데이터에 적용하기](#새-데이터에-적용하기) | 과제마다 바꾸는 네 가지 |
| [환경](#환경-conda-env) | conda env 11개 |
| [참조 데이터](#참조-데이터) | DB 경로·준비 |
| [MetaPhlAn DB 버전](#metaphlan-db-버전을-고정하는-이유) | **가장 중요한 설계 결정** |
| [조립](#조립-metaspades-와-megahit) | metaSPAdes vs MEGAHIT |
| [도구 버전](#도구-버전) | 무엇을 왜 고정했나 |
| [단위](#단위-rpkm-과-copiescell) | RPKM / copies/cell |
| [최종 산출물](#최종-산출물) | 어떤 표가 남고 열이 뭔가 |
| [공유 서버](#공유-서버에서-돌리기) | 코어·메모리 예절 |
| [알아둘 것](#알아둘-것) | 설계상 함정 |
| [로그](#로그는-어디-있나) | 로그·버전 기록 위치 |
| [문제가 생기면](#문제가-생기면) | 증상별 대처 |
| [파일 배치](#파일-배치) | 전체 트리 |

---

## 빠른 시작

이 서버(`cbnu`)에서는 **리드 위치만 알려주면 된다.**

```bash
git clone https://github.com/hogubangbang-maker/Chan_Shotgun_pipeline.git
cd Chan_Shotgun_pipeline

mkdir -p input && ln -s /경로/to/fastq input/reads    # 리드 위치
bash setup/setup_databases.sh check                   # DB 점검 (1초)
nohup bash run_all.sh > run_all.out 2>&1 &            # 00_Shared + 01_Read_based
```

파일명이 `<샘플>_R1.fastq.gz` / `<샘플>_R2.fastq.gz` 규칙이면 더 건드릴 게 없다.
아니면 `R1_SUF`/`R2_SUF` 를, 숙주가 돼지가 아니면 `HOST_BT2_IDX` 를 바꾼다
(→ [새 데이터에 적용하기](#새-데이터에-적용하기)).

조립은 무겁기 때문에 기본에 들어 있지 않다. 따로 부른다.

```bash
ASSEMBLER=megahit nohup bash run_all.sh asm > asm.out 2>&1 &
```

**다른 서버로 옮기려면** conda env 11개와 DB 를 따로 갖춰야 한다
(→ [환경](#환경-conda-env), [참조 데이터](#참조-데이터)). 저장소에 들어 있는 건 스크립트뿐이다.

---

## 구조

큰 갈래가 위, 그 안에 단계가 들어간다. **단계마다 디렉터리 하나** — 그 안에 스크립트가 있고
출력도 그 안에 쌓인다. 어떤 단계가 뭘 만들었는지 찾으려고 폴더를 뒤질 일이 없다.

```
00_Shared/          어느 갈래로 가든 반드시 거치는 전처리·QC
01_Read_based/      리드를 그대로 쓰는 분석 (조립 안 함)
02_Assembly_based/  컨티그를 만들고 그걸 쓰는 분석 — 갈래가 여럿이다
```

갈래가 늘어나는 건 `02` 쪽이다. **MAG·plasmid·virus 는 조립의 형제가 아니라 컨티그의
소비자**이므로 `02` 안의 단계로 들어간다. 셋 다 같은 컨티그와 같은 BAM 을 쓰기 때문에,
위로 꺼내 놓으면 공용 산출물을 갈래마다 다시 만들게 된다.

**단계 안에 또 한 겹을 두지 않는다** (`02_Assembly_based/07_MAG/metabat2/script.sh` 같은 식).
`.gitignore` 가 `*/*/출력/` 패턴으로 되어 있어 세 겹이 되면 전부 빗나가고, 경로도 길어진다.
한 단계에서 **도구를 골라 쓰는 경우**(조립)만 디렉터리 안에 도구별 스크립트를 둔다.

---

## 단계

### `00_Shared/` — 공용 전처리·QC

| 단계 | 도구 | 주 출력 |
|---|---|---|
| `01_fastqc/` | FastQC — raw·trimmed·clean 품질 | `{raw,trimmed,clean}/*_fastqc.html` |
| `02_multiqc/` | MultiQC — 전 단계 로그를 한 장으로 | `*multiqc_report.html` |
| `03_fastp/` | fastp — 어댑터·품질 트리밍 | `fastq/*.fastp.fastq.gz` |
| `04_host_removal/` | bowtie2 — 숙주 리드 제거 (**없으면 건너뜀**) | `fastq/*_clean_R{1,2}.fastq.gz` |
| `99_summary/` | 실행 점검표 | `pipeline_summary.tsv` |

`01_fastqc` 와 `02_multiqc` 는 일부러 **두 번** 돈다. FastQC 는 그 시점에 있는 리드를 전부
보므로, 처음에는 raw 만, 전처리 뒤에 다시 돌면 trimmed·clean 까지 채운다. 그래야 MultiQC
한 장에 raw → trimmed → clean 변화가 다 들어간다. 이미 만든 보고서는 건너뛴다.

### `01_Read_based/` — 리드 기반

| 단계 | 도구 | 주 출력 |
|---|---|---|
| `01_metaphlan/` | MetaPhlAn — 리드 수준 분류 | `profiles/*_profile.tsv` |
| `02_humann/` | HUMAnN — 기능 프로필 (01 프로필 재사용) | `humann/<S>/*.tsv` |
| `03_merge/` | 샘플 × feature 표 + CPM + KO 변환 | `tables/*.tsv` |
| `04_CARD_ARG/` | CARD + DIAMOND blastx | `diamond/*.tsv` |
| `05_VFDB_VF/` | VFDB + DIAMOND blastx | `diamond/*.tsv` |
| `06_microbecensus/` | MicrobeCensus — 세포 수(GE) 추정 | `microbecensus_summary.tsv` |
| `07_percell/` | ARG·VF 정량 (RPKM + copies/cell) | `tables/*.tsv` |

의존 관계는 선형이 아니다. `04`·`05`·`06` 은 `00_Shared` 만 끝나면 `01`·`02` 와 **동시에**
돌릴 수 있다.

### `02_Assembly_based/` — 조립 기반

| 단계 | 도구 | 주 출력 |
|---|---|---|
| `01_assembly/` | **metaspades.sh** 또는 **megahit.sh** (골라서) | `<도구>/contigs/<S>.contigs.fa` |
| `02_Quast/` | QUAST — 조립 품질 | `<도구>/report.html` |

**예약 번호** — 아직 스크립트가 없는 단계. 번호만 잡아 두고, 디렉터리는 그 단계의 스크립트가
생길 때 만든다 (빈 폴더는 안 만든다).

| 번호 | 들어갈 것 | 메모 |
|---|---|---|
| `03_dbcan` | `run_dbcan.sh` | CAZyme. 컨티그를 직접 받는다 (prodigal 불필요) |
| `04_mapping` | `bowtie2_map.sh` | 리드를 컨티그에 되맞춤 → BAM·depth. **조립 갈래의 공용 길목** |
| `05_CARD_ARG` | `rgi.sh` | 컨티그 수준 ARG (리드 수준은 `01_Read_based/04`) |
| `06_VFDB_VF` | | 컨티그 수준 VF |
| `07_MAG` | `metabat2.sh` `semibin.sh` `dastool.sh` `checkm2.sh` `gtdbtk.sh` `drep.sh` | |
| `08_genomad` | `genomad.sh` | plasmid 와 virus 를 **한 번에** 분류해 낸다 |
| `09_Plasmid` | `mob_suite.sh` `plasmidfinder.sh` | `08` 의 plasmid 서열을 받는다 |
| `10_Virus` | `checkv.sh` `votu.sh` `iphop.sh` | `08` 의 virus 서열을 받는다 |

두 가지가 번호 배치의 이유다.

- **`04_mapping` 이 앞에 있는 이유** — MAG binning 의 depth, plasmid·virus 의 존재비,
  컨티그 수준 ARG/VF 정량이 전부 같은 BAM 을 쓴다. 샘플당 수십 GB 라 갈래마다 다시 만들면 안 된다.
- **`08_genomad` 을 따로 뺀 이유** — geNomad 는 plasmid 와 virus 를 한 번에 분류한다.
  `09`·`10` 에 각각 두면 같은 geNomad 를 두 번 돌리거나 남의 디렉터리를 읽어야 한다.

---

## 데이터 흐름

어느 단계가 어느 단계의 출력을 읽는지. **선형이 아니다** — `00_Shared` 만 끝나면 그 아래가
동시에 갈라진다.

```
input/reads  (<샘플>_R1.fastq.gz / _R2.fastq.gz)
     │
     ├──────────────────────────► 00_Shared/01_fastqc        raw/
     │
     └─► 00_Shared/03_fastp      fastq/*.fastp.fastq.gz
              │
              ├─────────────────► 00_Shared/01_fastqc        trimmed/
              │
              └─► 00_Shared/04_host_removal   fastq/*_clean_R{1,2}.fastq.gz
                       │                      (HOST_BT2_IDX 가 비면 그대로 통과)
                       ├─────────► 00_Shared/01_fastqc        clean/
                       │                   └─► 00_Shared/02_multiqc   *multiqc_report.html
                       │
      ┌────────────────┼──────────────┬──────────────┬─────────────────────┐
      │                │              │              │                     │
  01_Read_based/   04_CARD_ARG    05_VFDB_VF   06_microbecensus    02_Assembly_based/
   01_metaphlan     diamond/       diamond/     microbecensus_       01_assembly
   profiles/*.tsv      │              │         summary.tsv        <도구>/contigs/*.fa
      │                └──────┬───────┴──────────────┘                     │
      ▼                       ▼                                            ▼
  01_Read_based/        01_Read_based/07_percell                 02_Assembly_based/
   02_humann             tables/{percell,rpkm}_*.tsv                02_Quast
   humann/<S>/*.tsv                                              <도구>/report.html
      │
      ▼
  01_Read_based/03_merge
   tables/*.tsv  (metaphlan_*, humann_*, ko_*)
```

| 단계 | 입력 | 비고 |
|---|---|---|
| `00_Shared/03_fastp` | `input/reads` | 모든 것의 출발점 |
| `00_Shared/04_host_removal` | `03_fastp/fastq` | 숙주 없으면 링크만 걸고 통과 |
| `01_Read_based/01_metaphlan` | `04_host_removal/fastq` | |
| `01_Read_based/02_humann` | `04_host_removal/fastq` + **`01_metaphlan/profiles`** | 프로필을 재사용해 MetaPhlAn 을 두 번 돌리지 않는다 |
| `01_Read_based/03_merge` | `01_metaphlan/profiles` + `02_humann/humann` | 샘플별 결과를 하나의 표로 |
| `01_Read_based/04_CARD_ARG` | `04_host_removal/fastq` | `01`·`02` 와 **동시 실행 가능** |
| `01_Read_based/05_VFDB_VF` | `04_host_removal/fastq` | 〃 |
| `01_Read_based/06_microbecensus` | `04_host_removal/fastq` | 〃 |
| `01_Read_based/07_percell` | `04`+`05`+`06` 의 출력 | `06` 이 없으면 RPKM 만 내고 copies/cell 은 건너뛴다 |
| `02_Assembly_based/01_assembly` | `04_host_removal/fastq` | 리드 기반과 완전히 독립 |
| `02_Assembly_based/02_Quast` | `01_assembly/<도구>/contigs` | 컨티그가 있는 조립기를 알아서 찾는다 |

`run_all.sh` 는 이 순서를 지켜 **순차로** 돌린다. 급하면 갈래를 나눠 동시에 띄워도 된다 —
다만 `JOBS × THREADS` 합계가 서버 코어를 넘지 않게 할 것.

```bash
nohup bash run_all.sh metaphlan humann merge > a.out 2>&1 &
nohup bash run_all.sh card vfdb microbecensus percell > b.out 2>&1 &
```

---

## 실행

```bash
bash setup/setup_databases.sh check      # DB 가 다 있는지 먼저 확인
nohup bash run_all.sh > run_all.out 2>&1 &
```

**단계는 번호가 아니라 이름으로 고른다.** 갈래마다 `01` 부터 다시 번호를 매기므로
(`00_Shared/01_fastqc` 와 `01_Read_based/01_metaphlan` 이 둘 다 "01") 번호로는 가리킬 수 없다.
이름은 안 겹치고, 디렉터리를 재배치해도 안 바뀐다.

```bash
bash run_all.sh list                # 단계 이름 목록
bash run_all.sh                     # 00_Shared + 01_Read_based (조립 제외)
bash run_all.sh shared              # 00_Shared 만
bash run_all.sh read                # 01_Read_based 만
bash run_all.sh asm                 # 02_Assembly_based 만
bash run_all.sh all                 # 전부
bash run_all.sh card vfdb percell   # 지정한 단계만
```

단계를 직접 돌려도 된다.

```bash
bash 01_Read_based/01_metaphlan/01_metaphlan.sh
JOBS=12 THREADS=5 bash 01_Read_based/04_CARD_ARG/04_CARD_ARG.sh
```

**조립은 기본에 넣지 않았다.** metaSPAdes 는 샘플당 수 시간에 수십~수백 GB 를 쓴다.
공유 서버에서 `bash run_all.sh` 한 줄이 그걸 조용히 띄우면 안 되므로, `asm`·`all` 이나
이름으로 명시해야 돌아간다.

---

## 새 데이터에 적용하기

바꿀 건 보통 네 가지뿐이고, 전부 `config.sh` 에 있다.

**1. 리드 위치**

```bash
mkdir -p input && ln -s /경로/to/fastq input/reads
```

**2. 파일명 규칙** — 샘플명은 접미사를 뗀 부분이고, 이후 모든 단계가 그 이름을 쓴다.

```bash
export R1_SUF=_1.fastq.gz  R2_SUF=_2.fastq.gz          # 또는
export R1_SUF=_R1_001.fastq.gz  R2_SUF=_R2_001.fastq.gz
```

**3. 숙주 유전체**

```bash
# 이미 있는 것
export HOST_BT2_IDX=$DB_ROOT/Bowtie2_indexes/Pig/Sscrofa11.1
export HOST_BT2_IDX=$DB_ROOT/Bowtie2_indexes/Human/GRCh38_noalt_decoy_as

# 새로 만들기
bash setup/setup_databases.sh host /경로/genome.fna Mouse_GRCm39

# 숙주가 없는 데이터 (환경 시료 등) — 비워 두면 04_host_removal 을 건너뛴다
export HOST_BT2_IDX=
```

**4. 코어 수** — `JOBS × THREADS` 가 총 사용 코어다. 기본 6 × 5 = 30.

그 외 분석 파라미터(`MIN_LEN`, `DMND_ID`, `MIN_AA`, `EXCLUDE_ARO` …)는 `config.sh` 의
"5. 분석 파라미터" 절에 모여 있다. 바꾸면 결과가 바뀌니 과제 문서에 기록할 것.

**전제:** Illumina paired-end. single-end 는 지원하지 않는다 — `00_Shared` 전부와
`01_Read_based` 의 `04`~`06` 이 R1/R2 쌍을 전제한다.

---

## 환경 (conda env)

스크립트는 conda env 를 **이름으로** 부른다. `config.sh` 의 `ENV_*` 가 그 이름이고,
`CONDA_BASE` 가 miniconda 위치다. env 를 activate 하지 않고 돌려도 된다 — 각 단계가
알아서 자기 env 를 쓴다.

```bash
export CONDA_BASE=/home/cbnu/miniconda3     # 기본값
export ENV_METAPHLAN=metaphlan41            # env 이름이 다르면 여기만 바꾼다
```

이 서버에는 아래 11개가 **이미 다 있다.** 없으면 그 단계 시작할 때 바로 멈추고
`ERROR: conda env 없음: <이름>` 을 찍는다 — 몇 시간 돌리다 중간에 죽지 않게.

| env | 도구 | 쓰는 단계 |
|---|---|---|
| `fastqc` | FastQC 0.12.1 | `00_Shared/01_fastqc` |
| `multiqc` | MultiQC 1.33 | `00_Shared/02_multiqc` |
| `fastp` | fastp 1.1.0 | `00_Shared/03_fastp` |
| `bowtie2` | bowtie2 2.5.5 + samtools 1.24 | `00_Shared/04_host_removal` |
| `metaphlan41` | MetaPhlAn 4.1.1 | `01_Read_based/01_metaphlan` |
| `humann` | HUMAnN 3.9 | `01_Read_based/02_humann`, `03_merge` |
| `dbcan` | DIAMOND 2.2.8 | `01_Read_based/04_CARD_ARG`, `05_VFDB_VF` |
| `microbecensus` | MicrobeCensus 1.1.0 | `01_Read_based/06_microbecensus` |
| `spades43` | SPAdes 4.3.0 | `02_Assembly_based/01_assembly/metaspades.sh` |
| `megahit` | MEGAHIT 1.2.9 | `02_Assembly_based/01_assembly/megahit.sh` |
| `quast` | QUAST 5.3.0 | `02_Assembly_based/02_Quast` |

집계용 파이썬(pandas 필요)은 전용 env 를 만들지 않고 있는 걸 가리킨다.

```bash
export PY_PANDAS=$CONDA_BASE/envs/metaphlan42/bin/python   # 기본값
```

**예약 단계의 도구도 이 서버에는 대부분 깔려 있다** — `dbcan` `metabat2` `semibin2`
`dastool` `checkm2` `gtdbtk` `drep` `genomad` `check_v` `mob_suite` `plasmidfinder` `coverm`.
스크립트만 쓰면 된다. (`rgi`, `iphop` 은 아직 없다.)

> 다른 서버로 옮기면 이 11개를 직접 만들어야 한다. env 생성 스크립트는 아직 없다 —
> 지금은 이 서버 기준 프로토콜이다.

---

## 참조 데이터

```bash
bash setup/setup_databases.sh check              # 뭐가 있고 없는지
bash setup/setup_databases.sh vfdb               # VFDB setB DIAMOND DB 생성
bash setup/setup_databases.sh komap              # KO 매핑 확보
bash setup/setup_databases.sh host <fa> <이름>   # 숙주 bowtie2 index 생성
```

| DB | 기본 경로 | 비고 |
|---|---|---|
| MetaPhlAn | `$DB_ROOT/CHOCOPhlAnSGB_mpa_vJun23_202307` | **버전 고정 — 아래 참고** |
| ChocoPhlAn | `$DB_ROOT/HUMAnN_DB/chocophlan201901` | HUMAnN nucleotide |
| UniRef90 | `$DB_ROOT/HUMAnN_DB/uniref` | HUMAnN protein |
| KO 매핑 | `$DB_ROOT/HUMAnN_DB/utility_mapping/map_ko_uniref90.txt.gz` | 없으면 KO 변환만 건너뜀 |
| CARD | `$DB_ROOT/CARD/card_v4.0.2_homolog.dmnd` | protein homolog model |
| VFDB | `$DB_ROOT/VFDB_20261009/VFDB_setB.{dmnd,faa}` | setB(full). `.faa` 는 주석용 |
| 숙주 | `$DB_ROOT/Bowtie2_indexes/<이름>/<이름>` | 선택 |

---

## MetaPhlAn DB 버전을 고정하는 이유

이 프로토콜에서 가장 중요한 설계 결정이다.

HUMAnN 3.9 는 SGB→종 매핑표를 패키지 안에 **고정으로** 들고 있다:

```
humann/data/misc/humann3_sgb_map.Jun23.tsv   (12,020 SGB, 2024-03)
```

즉 HUMAnN 3.9 는 `vJun23_202307` DB 를 전제한다. 더 새 DB 로 만든 프로필을
`--taxonomic-profile` 로 넣으면, 맵에 없는 SGB 는 pangenome 선별에서 **조용히** 빠진다.
에러도 경고도 없다.

돼지 장내 시료 200개(`vJan26_202605` 프로필)로 측정한 실제 손실:

| | |
|---|---|
| 검출 SGB | 1,278 종 |
| Jun23 맵에 없는 것 | **965 종 (75.5 %)** |
| 그 SGB 의 상대존재비 비중 | **29.1 %** |

시료 종류에 따라 비율은 달라지지만 방향은 같다. `02_humann` 은 실행 전에 **당신 데이터에서**
이 비율을 직접 세어서, 5 % 를 넘으면 경고를 찍는다.

분류 결과의 최신성이 더 중요하면 `config.sh` 에서 바꿀 수 있다. 그때 선택지는 둘이다 —
위 손실을 감수하거나, `01_metaphlan` 을 두 DB 로 두 번 돌려 분류용과 HUMAnN 입력용을 나누거나.

> `METAPHLAN_INDEX` 를 `latest` 로 두면 안 된다. MetaPhlAn 이 온라인 확인 후 DB 를
> 내려받아 결과가 조용히 바뀐다. 재현성이 깨지는 가장 흔한 경로다.

---

## 조립: metaSPAdes 와 MEGAHIT

`01_assembly/` 안에 스크립트가 **둘** 있다. 골라서 돌린다.

```bash
bash 02_Assembly_based/01_assembly/metaspades.sh   # 정확도·연속성 우선. 느리고 메모리를 많이 쓴다
bash 02_Assembly_based/01_assembly/megahit.sh      # 속도·메모리 우선
```

둘 다 돌리면 `02_Quast` 가 나란히 비교해 준다. `run_all.sh` 로 돌릴 때 어느 쪽을 부를지는
`config.sh` 의 `ASSEMBLER` 가 정한다 (`metaspades` / `megahit` / `both`). `02_Quast` 는 이 값을
보지 않고 **실제로 컨티그가 있는 조립기**를 알아서 찾는다 — 설정과 실제가 어긋나 엉뚱한 걸
비교하는 일이 없게.

얕은 시료에서는 MEGAHIT 의 N50 이 더 높게 나오기도 한다 (커버리지가 낮으면 metaSPAdes 의
오류 교정이 불리하다). 깊이가 충분해지면 보통 뒤집힌다. 어느 쪽이 이 데이터에 맞는지는
`both` 로 한 번 돌려 `02_Quast` 로 확인하는 게 제일 확실하다.

**co-assembly 가 아니라 샘플별 단독 조립이다.** 여러 샘플을 합쳐 조립하면 균주가 섞여
키메라 컨티그가 늘어난다. 샘플별로 조립하고, 필요하면 나중에 묶는 쪽이 안전하다.

**scaffold 가 아니라 contig 를 쓴다.** scaffold 는 N 으로 이어붙인 추정이라 유전자 예측과
binning 에서 가짜 접합을 만든다. metaSPAdes 는 둘 다 내놓지만 이 파이프라인은
`contigs.fasta` 만 하류로 넘긴다.

컨티그 이름에는 샘플명을 붙인다 (`<샘플>_<원래이름>`). 나중에 여러 샘플 컨티그를 한곳에
모아도 출처를 잃지 않는다. `MIN_CONTIG` (기본 1000 bp) 미만은 버린다 — MAG binning 까지
갈 거면 1500 이 흔한 선택이다.

자원은 따로 설정한다. 리드 기반 단계와 성격이 전혀 다르기 때문이다.

```bash
export ASM_JOBS=2        # 동시에 조립할 샘플 수
export ASM_THREADS=16    # 샘플당 thread
export ASM_MEM_GB=200    # 샘플당 메모리 상한 (metaSPAdes --memory)
export ASM_TMP=/빠른/디스크   # metaSPAdes 는 임시파일을 많이 쓴다. 지정하면 크게 빨라진다
```

`ASM_JOBS × ASM_MEM_GB` 가 서버 메모리를 넘으면 스크립트가 경고한다. metaSPAdes 는 상한을
넘으면 **스스로 멈춘다** — OOM 으로 서버를 죽이지 않게 하는 장치이므로 상한을 꼭 둘 것.
중간에 끊긴 metaSPAdes 는 다시 실행하면 `--continue` 로 이어붙는다.

QUAST 는 **참조 유전체 없이** 돈다. 메타게놈에는 "정답" 유전체가 없고, `metaquast` 의 참조
자동 검색은 네트워크로 유전체를 내려받아 결과를 바꾼다. 그래서 misassembly·genome fraction 은
나오지 않고 연속성 지표(N50, 길이 분포)만 나온다 — 메타게놈 조립 비교에서 실제로 쓰는 쪽이다.

---

## 도구 버전

이 서버에 깔린 것을 그대로 쓴다 — 버전 목록은 [환경](#환경-conda-env) 절에 있다.
**실제로 돈 버전은 각 단계의 `VERSIONS.txt`** 에 남으니, 논문에 적을 땐 거기서 긁어올 것.

올리지 않는 이유가 하나 있다. **MetaPhlAn 4.1.1 은 일부러 고정한 것**이다. 4.2·4.3 이
나와 있지만 HUMAnN 이 3.9 에 머무르는 한 올려서 얻는 것보다 잃는 게 크다 —
위의 [DB 버전 절](#metaphlan-db-버전을-고정하는-이유) 참고. 나머지 도구는 올려도
결과 해석이 달라지지 않지만, 한 과제 안에서는 섞지 말 것.

---

## 단위: RPKM 과 copies/cell

`07_percell` 이 두 단위를 **모두** 낸다.

| 단위 | 언제 나오나 | 쓰임 |
|---|---|---|
| **RPKM** | `04_CARD_ARG`·`05_VFDB_VF` 만 끝나면 바로 | 빠른 스크리닝 |
| **copies/cell** | `06_microbecensus` 까지 끝나야 | 보고용 주 단위 |

RPKM 은 분모가 전체 리드라, 숙주나 식이 유래 DNA 가 남아 있으면 과소평가된다.
copies/cell 은 MicrobeCensus 의 genome equivalents 로 나눠 "세포당 몇 카피"가 된다.

**copies/cell 의 알려진 약점:** GE 의 분모 `total_bases` 에 비세균 DNA(숙주 잔여, 식이,
식물)가 들어간다. 그런 DNA 가 많은 샘플은 GE 가 부풀어 copies/cell 이 과소평가된다.
세균 비율이 낮은 시료(소장, 피부, 조직)에서 뚜렷하다.

hit 필터는 두 단위가 같다 — 정렬 ≥ `MIN_AA` aa, 리드당 bitscore 최고 1개, `EXCLUDE_ARO` 제외.

---

## 최종 산출물

이 프로토콜이 끝나면 아래 표들이 남는다. 전부 **행 = feature, 열 = 샘플** 형태라
R·파이썬으로 바로 읽어서 군을 나누든 그림을 그리든 하면 된다.

### `01_Read_based/03_merge/tables/` — 분류·기능

| 파일 | 행 | 단위 |
|---|---|---|
| `metaphlan_merged.tsv` | 전 분류 단계 (`clade_name`) | 상대존재비 % |
| `metaphlan_phylum.tsv` / `_genus.tsv` / `_species.tsv` | 해당 단계만 | 상대존재비 % |
| `humann_genefamilies.tsv` | UniRef90 | RPK |
| `humann_genefamilies_cpm.tsv` | UniRef90 | **CPM** |
| `humann_genefamilies_cpm_{stratified,unstratified}.tsv` | 종별 분해 / 합계 | CPM |
| `humann_pathabundance*.tsv` | MetaCyc pathway | RPK, CPM |
| `humann_pathcoverage.tsv` | MetaCyc pathway | 0–1 |
| `ko_rpk.tsv` / `ko_cpm.tsv` | KEGG KO | RPK, CPM |
| `ko_cpm_{stratified,unstratified}.tsv` | 종별 분해 / 합계 | CPM |

`metaphlan_species.tsv` 의 `clade_name` 은 전체 계통 경로를 그대로 쓴다
(`k__Bacteria|p__…|s__Lactobacillus_amylovorus`). 종명만 필요하면 `|` 로 잘라서 마지막 조각을 쓴다.

**stratified / unstratified** — HUMAnN 결과는 `UniRef90_xxx` (합계) 행과
`UniRef90_xxx|g__Bacteroides.s__B_uniformis` (어느 종이 기여했는지) 행이 섞여 있다.
보통 쓰는 건 unstratified 쪽이고, "이 기능을 누가 하고 있나"를 볼 때 stratified 를 쓴다.
`UNMAPPED`·`UNINTEGRATED` 행이 들어 있으니 비율을 계산하기 전에 뺄지 결정할 것.

### `01_Read_based/07_percell/tables/` — ARG·VF 정량

같은 내용을 두 단위로 낸다. `percell_*` = copies/cell, `rpkm_*` = RPKM.

| 파일 | 행 | 추가 열 |
|---|---|---|
| `percell_arg_aro.tsv` | ARO 하나 = 유전자 하나 | `gene`, `drug_class` |
| `percell_arg_class.tsv` | 약제 계열 (`drug_class`) | |
| `percell_vf_gene.tsv` | VF 유전자 (`KPHS_35590 \| Capsule (VF0560)`) | |
| `percell_vf_category.tsv` | VF 범주 (Adherence, Toxin …) | |
| `sample_summary.tsv` | **샘플 하나 = 한 행** | 아래 참고 |

`sample_summary.tsv` 는 방향이 반대다 (행 = 샘플). 전체 그림을 한눈에 보는 표다.

```
sample  read_pairs  ARG_hit_reads  ARG_rpkm_total  VF_hit_reads  VF_rpkm_total  GE  ARG_per_cell  VF_per_cell
```

`GE` 가 MicrobeCensus 의 genome equivalents — copies/cell 의 분모다.
`06_microbecensus` 를 안 돌렸으면 `GE`·`*_per_cell` 열이 비고 `percell_*.tsv` 는 안 만들어진다.

### `00_Shared/99_summary/` — 점검표

| 파일 | 내용 |
|---|---|
| `pipeline_summary.tsv` | 샘플별 리드 수 변화 (raw → trimmed → clean), 숙주 제거율 |
| `step_completeness.tsv` | 샘플 × 단계 통과 여부 |

**무엇도 자동으로 버리지 않는다.** 기준에 걸리는 샘플을 알려줄 뿐이고,
제외 여부는 과제에서 정할 일이다.

### `02_Assembly_based/` — 조립

| 파일 | 내용 |
|---|---|
| `01_assembly/<도구>/contigs/<샘플>.contigs.fa` | 최종 컨티그 (`MIN_CONTIG` 이상, 이름에 샘플명) |
| `01_assembly/<도구>/assembly_stats.tsv` | contigs, total_bp, longest_bp, N50, ≥5kb, ≥50kb |
| `02_Quast/<도구>/report.html` | QUAST 보고서 |
| `02_Quast/assembly_comparison.tsv` | 두 조립기를 돌렸으면 나란히 비교 |

---

## 공유 서버에서 돌리기

모든 스크립트가 `nice -n 15` 로 돈다.

```bash
TASKSET=0-31 JOBS=8 THREADS=4 bash run_all.sh    # 코어를 특정 범위에 묶기
HUMANN_JOBS=1 HUMANN_THREADS=16 bash 01_Read_based/02_humann/02_humann.sh   # 메모리가 빠듯할 때
```

단계별 병목이 다르다.

- `03_fastp`, `04_CARD_ARG`, `05_VFDB_VF` — **I/O·압축 해제** 병목. `THREADS` 보다 `JOBS` 를
  키우는 쪽이 빠르다 (DIAMOND 시간의 상당 부분인 "Loading query sequences" 가 단일 스레드다).
- `04_host_removal`, `01_metaphlan` — CPU 병목. `--mm` 으로 index 메모리를 공유하므로
  `JOBS` 를 올려도 메모리는 덜 는다.
- `02_humann` — **메모리** 병목. 기본 `HUMANN_JOBS=2`. 올리기 전에 `free -g` 로 확인할 것.
- `07_percell` — 짧고 CPU 를 쓴다. `-t` 는 결과에 영향이 없다.

---

## 알아둘 것

**MetaPhlAn 을 두 번 돌리지 않는다.** `02_humann` 이 `--taxonomic-profile` 로 `01_metaphlan` 의
프로필을 넘긴다. 이걸 빼면 HUMAnN 이 자기가 들고 있는 **MetaPhlAn 3.0.14** 로 다시 돌린다 —
느리고, 결과도 `01_metaphlan` 과 달라진다.

**`01_metaphlan` 의 SAM 은 기본으로 안 남긴다** (`SAVE_SAM=0`). 다만 StrainPhlAn(균주 수준
분석)은 이 SAM 에서만 시작할 수 있다. 나중에 균주 분석을 하기로 하면 MetaPhlAn 을 전 샘플
다시 돌려야 하고, 그 비용이 보통 디스크값보다 크다. **가능성이 있으면 처음부터 `SAVE_SAM=1`.**
`mapout` 은 항상 남긴다 — 작고, 같은 DB 로 재프로파일링할 때 정렬을 건너뛴다.

**`02_humann` 은 샘플당 원본 2배의 디스크를 쓴다.** HUMAnN 이 단일 파일 입력만 받아서
R1+R2 를 `cat` 으로 합치기 때문이다. 합친 파일은 샘플이 끝나는 즉시 지우지만 동시에
`HUMANN_JOBS` 개가 존재한다. `MIN_DISK_GB`(기본 50) 아래로 떨어지면 그 샘플을 멈춘다.

**`04_host_removal` 은 한쪽만 붙은 pair 도 버린다** (`samtools -f 12`). 숙주 유래일 가능성이
높고, 남기면 짝이 깨져 하위 도구가 틀어진다.

**모든 단계는 이어서 돌릴 수 있다.** 끝난 샘플은 건너뛴다. 중간에 죽어도 다시 실행하면 된다.
완료 판정은 파일 크기가 아니라 `.done` 표시나 내용 확인으로 한다 — ARG 가 하나도 없는 샘플의
빈 결과를 "실패"로 오인하지 않기 위해서다.

**`99_summary` 는 자동으로 아무것도 버리지 않는다.** 기준에 걸리는 샘플을 알려줄 뿐이다.
무엇을 제외할지는 과제에서 정할 일이다.

---

## 로그는 어디 있나

```
logs/run_<날짜>_<시각>.log          run_all.sh 통합 로그 (모든 단계)
<갈래>/<단계>/logs/<샘플>.*.log     샘플별 도구 로그
<갈래>/<단계>/run.out               집계 스크립트 출력
<갈래>/<단계>/VERSIONS.txt          그 단계가 실제로 쓴 도구·DB·파라미터
<갈래>/<단계>/timing.tsv            샘플별 소요시간
```

`VERSIONS.txt` 는 단계가 끝날 때마다 다시 쓴다. **논문에 적을 버전·파라미터는 여기서
긁어오면 된다** — 기억이나 이 README 가 아니라, 그때 실제로 돈 값이다.
조립은 한 디렉터리에 조립기가 둘이라 `VERSIONS.metaspades.txt` 처럼 도구별로 나뉜다.

---

## 문제가 생기면

**`ERROR: config.sh 를 찾을 수 없습니다`**
스크립트를 저장소 밖으로 복사해서 돌렸다. 각 스크립트는 자기 위치에서 위로 올라가며
`config.sh` 를 찾는다 — 저장소 안에서 돌려야 한다. (경로를 `../..` 처럼 세어서 박아두면
디렉터리를 한 겹 옮길 때마다 조용히 깨진다. 이 저장소가 실제로 그 버그로 전 스크립트가
안 돌던 적이 있어서 탐색 방식으로 바꿨다.)

**`ERROR: conda env 없음: <이름>`**
`conda env list` 로 확인하고 `config.sh` 의 해당 `ENV_*` 를 실제 이름으로 바꾼다.
단계 시작 직후에 멈추므로 몇 시간 버리지는 않는다.

**MetaPhlAn 이 멈춘 것 같다 — 몇 분째 아무 출력이 없다**
멈춘 게 아니라 **인덱스를 올리는 중**이다. `mpa_vJun23` 은 수 GB짜리라 첫 로딩에 몇 분
걸린다. `ps -eo pid,etime,cmd | grep bowtie2` 로 살아 있는지 확인할 것 — 돌고 있으면
기다리면 된다. 로그가 안 늘어난다고 실패로 단정하지 말 것.

**`SGB 매핑 경고: ...% 가 Jun23 맵에 없습니다`**
MetaPhlAn DB 와 HUMAnN 버전이 어긋났다. → [MetaPhlAn DB 버전을 고정하는 이유](#metaphlan-db-버전을-고정하는-이유).
5 % 아래면 보통 무시해도 되고, 그보다 크면 DB 를 `vJun23_202307` 로 되돌리는 게 맞다.

**`03_merge` 가 `Zero gene tables were found to join` 을 찍는다**
`02_humann` 이 샘플별 하위 디렉터리에 결과를 쓰는데 `humann_join_tables` 는 기본으로
하위 디렉터리를 안 뒤진다. 지금은 `--search-subdirectories` 를 넣어 두었고 결과 파일
존재까지 확인하지만, 이 메시지가 보이면 `02_humann/humann/<샘플>/` 에 `*_genefamilies.tsv`
가 실제로 있는지부터 볼 것. (예전에 이 단계가 **exit 0 으로 조용히** 넘어간 적이 있다.)

**`02_multiqc` 가 리포트를 0개 찾는다**
MultiQC 는 앞 단계의 로그·zip 을 읽는다. `00_Shared/01_fastqc/{raw,trimmed,clean}/` 에
`*_fastqc.zip` 이 있는지 확인할 것. FastQC 를 안 돌렸거나, 돌렸다고 표시됐지만 실제로는
안 돌았을 수 있다 — 후자라면 `01_fastqc` 디렉터리의 리포트 **개수**를 직접 세어 본다.

**`02_humann` 이 디스크 부족으로 샘플을 멈춘다**
HUMAnN 은 단일 파일 입력만 받아서 R1+R2 를 합친다 → 샘플당 원본 2배. 동시에
`HUMANN_JOBS` 개가 존재한다. `MIN_DISK_GB`(기본 50) 아래로 떨어지면 그 샘플을 멈춘다.
`HUMANN_JOBS` 를 줄이거나 공간을 비울 것.

**metaSPAdes 가 중간에 죽었다**
그냥 다시 실행하면 `--continue` 로 이어붙는다 (`params.txt` 가 남아 있고 `contigs.fasta` 가
없으면 자동). 메모리 때문이면 `ASM_MEM_GB` 를 올리거나 `ASM_JOBS` 를 줄인다. metaSPAdes 는
상한을 넘으면 스스로 멈추므로 **상한을 꼭 둘 것** — 안 두면 서버를 OOM 으로 죽인다.

**MEGAHIT 이 `output directory already exists` 로 거부한다**
실패한 찌꺼기가 남아 있는 것이다. 스크립트가 재실행 시 알아서 지우고 처음부터 돌린다
(MEGAHIT 은 metaSPAdes 와 달리 이어서 돌리기를 지원하지 않는다).

**`ERROR: 알 수 없는 단계: <이름>`**
`bash run_all.sh list` 로 이름을 확인한다. 오타는 **돌리기 전에** 전부 걸러낸다 —
10번째 단계에서 오타로 멈추면 앞의 몇 시간이 아깝기 때문이다.

**결과가 비어 있는데 실패인가?**
ARG 나 VF 가 하나도 없는 샘플은 정상적으로 빈 결과를 낸다. 그래서 완료 판정을 파일 크기가
아니라 `.done` 표시나 내용 확인으로 한다. `99_summary/step_completeness.tsv` 로 어느 샘플이
어느 단계를 통과했는지 본다.

**중간에 멈췄다 / 다시 돌리고 싶다**
모든 단계가 이어서 돌릴 수 있다. 끝난 샘플은 건너뛰므로 그냥 같은 명령을 다시 실행하면
된다. 특정 샘플만 다시 돌리려면 그 샘플의 출력과 `.done` 을 지우고 실행한다.

---

## 파일 배치

```
Chan_Shotgun_pipeline/
├── config.sh                   모든 경로·파라미터. 과제마다 여기만 본다
├── run_all.sh                  순차 실행기 (list / shared / read / asm / all / 단계이름)
├── setup/
│   └── setup_databases.sh      DB 점검·생성 (check / vfdb / komap / host)
├── lib/                        여러 단계가 함께 쓰는 부분
│   ├── diamond_reads.sh        04_CARD_ARG·05_VFDB_VF 공용 DIAMOND 실행부
│   ├── assembly_common.sh      metaspades.sh·megahit.sh 공용부
│   ├── contig_filter.py        컨티그 길이 필터 + 샘플명 붙이기
│   └── assembly_stats.py       조립 요약표 (contigs, N50, …)
├── input/                      (gitignore) 리드 링크
├── logs/                       (gitignore) run_all.sh 통합 로그
│
├── 00_Shared/
│   ├── 01_fastqc/              단계마다 스크립트 하나 + 그 출력
│   ├── 02_multiqc/
│   ├── 03_fastp/
│   ├── 04_host_removal/
│   └── 99_summary/
│
├── 01_Read_based/
│   ├── 01_metaphlan/
│   ├── 02_humann/
│   ├── 03_merge/
│   ├── 04_CARD_ARG/
│   ├── 05_VFDB_VF/
│   ├── 06_microbecensus/
│   └── 07_percell/
│
└── 02_Assembly_based/
    ├── 01_assembly/            metaspades.sh / megahit.sh — 골라서 쓴다
    └── 02_Quast/
        (03_dbcan, 04_mapping, 05_CARD_ARG, 06_VFDB_VF,
         07_MAG, 08_genomad, 09_Plasmid, 10_Virus 는 번호만 예약)
```

출력은 전부 `.gitignore` 에 걸려 있다. 저장소에 올라가는 건 스크립트뿐이다.
