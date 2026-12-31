#!/bin/bash
# =============================================================================
#  01_Read_based/06_microbecensus  MicrobeCensus — 세포 수(genome equivalents, GE) 추정 (샘플 병렬)
#
#  왜 필요한가: ARG·VF·기능 유전자를 "상대 비율"로만 보면, 분모가 군집 구성에
#  따라 움직여서 비교가 흔들린다. GE 로 나누면 "세포당 카피 수"가 되어 단위가
#  생물학적으로 해석 가능해진다 (copies/cell).
#
#  원리: 앞쪽 N 리드에서 30개 단일 카피 유전자 family 를 찾아 평균 유전체 크기
#        (AGS)를 추정하고, GE = 전체 염기 수 / AGS.
#
#  입력 : 04_host_removal/fastq/<SAMPLE>_clean_R{1,2}.fastq.gz
#  출력 : 06_microbecensus/mc/<SAMPLE>.mc.txt
#         06_microbecensus/microbecensus_summary.tsv
#           sample, average_genome_size, total_bases, genome_equivalents
#         06_microbecensus/logs/
#
#  실행 : bash 01_Read_based/06_microbecensus/06_microbecensus.sh
#
#  주의 1: 설치본은 Python 3 에서 rapsearch 출력을 bytes 로 받아 깨진다
#          ('a bytes-like object is required'). mc_py3.py 가 그걸 우회한다.
#          설치된 패키지는 건드리지 않고 이 프로세스 안에서만 고친다.
#  주의 2: -t(스레드)는 결과에 영향이 없다. -n(리드 수)은 영향이 있다.
#  주의 3: GE 의 분모 total_bases 에는 사료·식물 DNA 도 들어간다. 사료 DNA 가
#          많은 샘플은 GE 가 부풀어 copies/cell 이 과소평가된다. 소장(공장·회장)
#          에서 뚜렷하다. 민감도 분석이 필요하면 copies/16S 를 같이 본다.
# =============================================================================
set -eo pipefail
STEP_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
# config.sh 를 위로 올라가며 찾는다.
# 경로를 ../.. 처럼 세어서 지정하면 디렉터리를 한 겹 옮길 때마다 조용히 깨진다
# (이 저장소가 실제로 그 버그로 전 스크립트가 안 돌던 적이 있다).
_cfg=$STEP_DIR; while [ "$_cfg" != / ] && [ ! -f "$_cfg/config.sh" ]; do _cfg=$(dirname "$_cfg"); done
[ -f "$_cfg/config.sh" ] || { echo "ERROR: config.sh 를 찾을 수 없습니다 ($STEP_DIR=$$STEP_DIR)" >&2; exit 1; }
# shellcheck disable=SC1091
source "$_cfg/config.sh"

IN_DIR=$D_HOST/fastq
require_path "$IN_DIR" "04_host_removal 출력"

MC_DIR=$STEP_DIR/mc
LOG_DIR=$STEP_DIR/logs
mkdir -p "$MC_DIR" "$LOG_DIR"

MC_PY=$CONDA_BASE/envs/$ENV_MC/bin/python
MC_SCRIPT=$CONDA_BASE/envs/$ENV_MC/bin/run_microbe_census.py
require_path "$MC_PY"     "microbecensus env 의 python"
require_path "$MC_SCRIPT" "run_microbe_census.py"

# mc_py3.py 는 설치 경로를 안에 박아 두면 환경이 바뀔 때 깨지므로 여기서 만든다
WRAP=$STEP_DIR/mc_py3.py
cat > "$WRAP" <<PY
"""MicrobeCensus 실행 래퍼 (Python 3 호환).
설치본은 rapsearch 출력을 bytes 로 받아 Python 3 에서
'a bytes-like object is required' 로 실패한다.
설치된 패키지는 건드리지 않고, 이 프로세스 안에서만 subprocess.Popen 을
텍스트 모드로 바꾼 뒤 원래 실행 스크립트를 그대로 돌린다.
이 파일은 06_microbecensus.sh 가 매 실행마다 다시 쓴다 (경로 고정 방지).
"""
import functools, runpy, subprocess
subprocess.Popen = functools.partial(subprocess.Popen, universal_newlines=True)
runpy.run_path("$MC_SCRIPT", run_name="__main__")
PY

export IN_DIR MC_DIR LOG_DIR MC_PY WRAP MC_NREADS THREADS NICE TASKSET

mapfile -t SAMPLES < <(sample_list "$IN_DIR" "_clean_R1.fastq.gz" | sort -V)
[ "${#SAMPLES[@]}" -gt 0 ] || { echo "ERROR: $IN_DIR 에 clean 리드가 없습니다" >&2; exit 1; }
log "START — ${#SAMPLES[@]} samples, JOBS=$JOBS THREADS=$THREADS, nice=$NICE, -n $MC_NREADS"

run_mc () {
    local s=$1
    local out=$MC_DIR/$s.mc.txt
    # 결과 파일이 있어도 genome_equivalents 가 없으면 중간에 죽은 것이다
    grep -q genome_equivalents "$out" 2>/dev/null && { echo "$s already done"; return 0; }
    if run_nice "$MC_PY" "$WRAP" -v -t "$THREADS" -n "$MC_NREADS" \
            "$IN_DIR/${s}_clean_R1.fastq.gz,$IN_DIR/${s}_clean_R2.fastq.gz" "$out" \
            > "$LOG_DIR/$s.log" 2>&1 \
       && grep -q genome_equivalents "$out"
    then
        echo "$s done"
    else
        echo "$s FAIL (log: $LOG_DIR/$s.log)"
        return 1
    fi
}
export -f run_mc

printf '%s\0' "${SAMPLES[@]}" \
    | xargs -0 -P "$JOBS" -n 1 bash -c 'run_mc "$1"' _ \
    | tee "$LOG_DIR/run.out" || true

# ---- 요약표 -----------------------------------------------------------------
python3 -I - "$MC_DIR" "$STEP_DIR/microbecensus_summary.tsv" <<'PY'
import glob, os, sys
mc_dir, out = sys.argv[1], sys.argv[2]
keys = ["average_genome_size", "total_bases", "genome_equivalents"]
rows = []
for p in sorted(glob.glob(os.path.join(mc_dir, "*.mc.txt"))):
    s = os.path.basename(p)[:-7]
    d = {}
    for line in open(p):
        if ":" in line:
            k, _, v = line.partition(":")
            d[k.strip()] = v.strip()
    if "genome_equivalents" in d:
        rows.append([s] + [d.get(k, "") for k in keys])
with open(out, "w") as fh:
    fh.write("\t".join(["sample"] + keys) + "\n")
    for r in rows:
        fh.write("\t".join(r) + "\n")
print(f"요약표: {out}  ({len(rows)} samples)")
PY

log "DONE -> $STEP_DIR/microbecensus_summary.tsv"

# ---- 이 단계가 실제로 쓴 버전·파라미터 기록 ----
{   print_versions
    echo "# microbecensus : $MC_SCRIPT"
    echo "# python        : $MC_PY"
    echo "# 사용 리드 수  : MC_NREADS=$MC_NREADS"
    echo "#   (GE = genome equivalents. 07_percell 의 copies/cell 분모다)"
} > "$STEP_DIR/VERSIONS.txt"
