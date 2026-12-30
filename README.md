# Chan_Shotgun_pipeline

Illumina paired-end 샷건 메타게놈 분석 **프로토콜**. 특정 과제용이 아니라, 어떤 샷건 데이터에도
돌아가도록 만든 것이다. 돼지든 사람이든 쥐든, 숙주가 아예 없는 환경 시료든 상관없다.

구조 원칙: **단계마다 디렉터리 하나.** 그 안에 스크립트가 있고, 출력도 그 안에 쌓인다.
어떤 단계가 뭘 만들었는지 찾으려고 폴더를 뒤질 일이 없다.

군을 나누고 통계를 내고 그림을 그리는 건 이 저장소의 일이 아니다. 여기까지가 **공통 전처리**이고,
그 다음은 과제마다 설계가 다르다. `09_summary` 는 "모든 샘플이 모든 단계를 통과했는가"만 본다.

---

## 실행 순서

| # | 디렉터리 | 하는 일 | 주 출력 |
|---|---|---|---|
| 00 | `00_fastp/` | 어댑터·품질 트리밍 | `fastq/*.fastp.fastq.gz` |
| 01 | `01_host_removal/` | 숙주 리드 제거 (**없으면 건너뜀**) | `fastq/*_clean_R{1,2}.fastq.gz` |
| 02 | `02_metaphlan/` | 리드 수준 분류 프로필 | `profiles/*_profile.tsv` |
| 03 | `03_humann/` | 기능 프로필 (02 프로필 재사용) | `humann/<S>/*.tsv` |
| 04 | `04_merge/` | 샘플 × feature 표 + CPM + KO 변환 | `tables/*.tsv` |
| 05 | `05_CARD_ARG/` | CARD 대상 DIAMOND blastx | `diamond/*.tsv` |
| 06 | `06_VFDB_VF/` | VFDB 대상 DIAMOND blastx | `diamond/*.tsv` |
| 07 | `07_microbecensus/` | 세포 수(GE) 추정 | `microbecensus_summary.tsv` |
| 08 | `08_percell/` | ARG·VF 정량 (RPKM + copies/cell) | `tables/*.tsv` |
| 09 | `09_summary/` | 실행 점검표 | `pipeline_summary.tsv` |

```bash
bash setup/setup_databases.sh check      # DB 가 다 있는지 먼저 확인
nohup bash run_all.sh > run_all.out 2>&1 &
```

의존 관계는 선형이 아니다. `05`·`06`·`07` 은 `01` 만 끝나면 `02`·`03` 과 **동시에** 돌릴 수 있다.

```bash
bash run_all.sh 05 06 07 08   # 일부만
bash 02_metaphlan/02_metaphlan.sh
JOBS=12 THREADS=5 bash 05_CARD_ARG/05_CARD_ARG.sh
```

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

# 숙주가 없는 데이터 (환경 시료 등) — 비워 두면 01 을 건너뛴다
export HOST_BT2_IDX=
```

**4. 코어 수** — `JOBS × THREADS` 가 총 사용 코어다. 기본 6 × 5 = 30.

그 외 분석 파라미터(`MIN_LEN`, `DMND_ID`, `MIN_AA`, `EXCLUDE_ARO` …)는 `config.sh` 의
"5. 분석 파라미터" 절에 모여 있다. 바꾸면 결과가 바뀌니 과제 문서에 기록할 것.

**전제:** Illumina paired-end. single-end 는 지원하지 않는다 — `00`~`02` 와 `05`~`07` 이
R1/R2 쌍을 전제한다.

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

시료 종류에 따라 비율은 달라지지만 방향은 같다. `03_humann` 은 실행 전에 **당신 데이터에서**
이 비율을 직접 세어서, 5 % 를 넘으면 경고를 찍는다.

분류 결과의 최신성이 더 중요하면 `config.sh` 에서 바꿀 수 있다. 그때 선택지는 둘이다 —
위 손실을 감수하거나, `02` 를 두 DB 로 두 번 돌려 분류용과 HUMAnN 입력용을 나누거나.

> `METAPHLAN_INDEX` 를 `latest` 로 두면 안 된다. MetaPhlAn 이 온라인 확인 후 DB 를
> 내려받아 결과가 조용히 바뀐다. 재현성이 깨지는 가장 흔한 경로다.

---

## 단위: RPKM 과 copies/cell

`08_percell` 이 두 단위를 **모두** 낸다.

| 단위 | 언제 나오나 | 쓰임 |
|---|---|---|
| **RPKM** | `05`·`06` 만 끝나면 바로 | 빠른 스크리닝 |
| **copies/cell** | `07` 까지 끝나야 | 보고용 주 단위 |

RPKM 은 분모가 전체 리드라, 숙주나 식이 유래 DNA 가 남아 있으면 과소평가된다.
copies/cell 은 MicrobeCensus 의 genome equivalents 로 나눠 "세포당 몇 카피"가 된다.

**copies/cell 의 알려진 약점:** GE 의 분모 `total_bases` 에 비세균 DNA(숙주 잔여, 식이,
식물)가 들어간다. 그런 DNA 가 많은 샘플은 GE 가 부풀어 copies/cell 이 과소평가된다.
세균 비율이 낮은 시료(소장, 피부, 조직)에서 뚜렷하다.

hit 필터는 두 단위가 같다 — 정렬 ≥ `MIN_AA` aa, 리드당 bitscore 최고 1개, `EXCLUDE_ARO` 제외.

---

## 공유 서버에서 돌리기

모든 스크립트가 `nice -n 15` 로 돈다.

```bash
TASKSET=0-31 JOBS=8 THREADS=4 bash run_all.sh    # 코어를 특정 범위에 묶기
HUMANN_JOBS=1 HUMANN_THREADS=16 bash 03_humann/03_humann.sh   # 메모리가 빠듯할 때
```

단계별 병목이 다르다.

- `00`, `05`, `06` — **I/O·압축 해제** 병목. `THREADS` 보다 `JOBS` 를 키우는 쪽이 빠르다
  (DIAMOND 시간의 상당 부분인 "Loading query sequences" 가 단일 스레드다).
- `01`, `02` — CPU 병목. `--mm` 으로 index 메모리를 공유하므로 `JOBS` 를 올려도 메모리는 덜 는다.
- `03` — **메모리** 병목. 기본 `HUMANN_JOBS=2`. 올리기 전에 `free -g` 로 확인할 것.
- `07` — 짧고 CPU 를 쓴다. `-t` 는 결과에 영향이 없다.

---

## 알아둘 것

**MetaPhlAn 을 두 번 돌리지 않는다.** `03_humann` 이 `--taxonomic-profile` 로 02 의 프로필을
넘긴다. 이걸 빼면 HUMAnN 이 자기가 들고 있는 **MetaPhlAn 3.0.14** 로 다시 돌린다 — 느리고,
결과도 02 와 달라진다.

**`02_metaphlan` 의 SAM 은 기본으로 안 남긴다** (`SAVE_SAM=0`). 다만 StrainPhlAn(균주 수준
분석)은 이 SAM 에서만 시작할 수 있다. 나중에 균주 분석을 하기로 하면 MetaPhlAn 을 전 샘플
다시 돌려야 하고, 그 비용이 보통 디스크값보다 크다. **가능성이 있으면 처음부터 `SAVE_SAM=1`.**
`mapout` 은 항상 남긴다 — 작고, 같은 DB 로 재프로파일링할 때 정렬을 건너뛴다.

**`03_humann` 은 샘플당 원본 2배의 디스크를 쓴다.** HUMAnN 이 단일 파일 입력만 받아서
R1+R2 를 `cat` 으로 합치기 때문이다. 합친 파일은 샘플이 끝나는 즉시 지우지만 동시에
`HUMANN_JOBS` 개가 존재한다. `MIN_DISK_GB`(기본 50) 아래로 떨어지면 그 샘플을 멈춘다.

**`01_host_removal` 은 한쪽만 붙은 pair 도 버린다** (`samtools -f 12`). 숙주 유래일 가능성이
높고, 남기면 짝이 깨져 하위 도구가 틀어진다.

**모든 단계는 이어서 돌릴 수 있다.** 끝난 샘플은 건너뛴다. 중간에 죽어도 다시 실행하면 된다.
완료 판정은 파일 크기가 아니라 `.done` 표시나 내용 확인으로 한다 — ARG 가 하나도 없는 샘플의
빈 결과를 "실패"로 오인하지 않기 위해서다.

**`09_summary` 는 자동으로 아무것도 버리지 않는다.** 기준에 걸리는 샘플을 알려줄 뿐이다.
무엇을 제외할지는 과제에서 정할 일이다.

---

## 파일 배치

```
Chan_Shotgun_pipeline/
├── config.sh              모든 경로·파라미터. 과제마다 여기만 본다
├── run_all.sh             00~09 순차 실행기
├── setup/
│   └── setup_databases.sh DB 점검·생성 (check / vfdb / komap / host)
├── lib/
│   └── diamond_reads.sh   05·06 이 함께 쓰는 DIAMOND 실행부
├── input/                 (gitignore) 리드 링크
├── 00_fastp/ … 09_summary/   단계마다 스크립트 + 출력
└── logs/                  run_all.sh 통합 로그
```

출력은 전부 `.gitignore` 에 걸려 있다. 저장소에 올라가는 건 스크립트뿐이다.
