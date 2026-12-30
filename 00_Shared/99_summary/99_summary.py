"""09  실행 요약 — 모든 단계의 샘플별 지표를 한 표로 모은다

이건 분석이 아니라 **점검**이다. 군을 나누거나 검정하거나 그림을 그리지 않는다.
그건 데이터마다 설계가 다르므로 이 프로토콜 밖의 일이다.

여기서 답하려는 질문은 하나다 — "모든 샘플이 모든 단계를 제대로 통과했는가?"

모으는 지표
  03_fastp          트리밍 전후 리드 수, Q30, 중복률
  04_host_removal   숙주 정렬률, 남은 리드쌍
  01_metaphlan      분류된 비율(%), 검출 종 수
  02_humann         UNMAPPED 비율, 소요 시간
  03_merge          (표 존재 여부만)
  05/06             ARG·VF hit 리드 수
  06_microbecensus  평균 유전체 크기, genome equivalents
  07_percell        총 ARG·VF (RPKM, copies/cell)

출력 (99_summary/)
  pipeline_summary.tsv    샘플 x 지표  ← 주 산출물
  step_completeness.tsv   단계별 완료/누락 샘플 수
  문제가 있는 샘플은 표준출력에 경고로 찍는다

실행: bash 00_Shared/99_summary/99_summary.sh
"""
import os
import sys
import glob
import json

import pandas as pd

REPO = os.environ["REPO"]
OUT = os.environ["D_SUMMARY"]

# 단계 경로는 config.sh 가 정한다. 여기에 번호를 박아 두면 단계를 하나 끼워넣을
# 때마다 이 파일이 조용히 엉뚱한 곳을 보게 된다 (실제로 그래서 한 번 깨졌다).
D = {k: os.environ[k] for k in
     ("D_FASTP", "D_HOST", "D_MPA", "D_HUMANN", "D_MERGE",
      "D_ARG", "D_VF", "D_MC", "D_PERCELL", "D_ASM", "D_QUAST")}
os.makedirs(OUT, exist_ok=True)

# 경고 기준 — 데이터 종류에 따라 적절한 값이 다르므로 환경변수로 바꿀 수 있게 둔다.
# 넘는다고 자동으로 제외하지 않는다. 무엇을 버릴지는 사용자가 정할 일이다.
MIN_READS = float(os.environ.get("WARN_MIN_READ_PAIRS", "1000000"))
MIN_CLASSIFIED = float(os.environ.get("WARN_MIN_CLASSIFIED_PCT", "10"))
MAX_UNMAPPED = float(os.environ.get("WARN_MAX_UNMAPPED_PCT", "60"))


def read_tsv(path, **kw):
    if os.path.exists(path) and os.path.getsize(path) > 0:
        try:
            return pd.read_csv(path, sep="\t", **kw)
        except Exception as e:                                  # noqa: BLE001
            print(f"  [경고] 읽기 실패 {path}: {e}")
    return None


cols = {}
present = {}

# ---- 00 fastp ---------------------------------------------------------------
d = read_tsv(f"{D['D_FASTP']}/fastp_summary.tsv", index_col=0)
if d is not None:
    present["03_fastp"] = set(d.index)
    cols["raw_read_pairs"] = d["reads_before"] / 2
    cols["trimmed_read_pairs"] = d["reads_after"] / 2
    cols["trim_kept_pct"] = (100 * d["reads_after"] / d["reads_before"]).round(2)
    cols["q30_after"] = (100 * d["q30_rate_after"]).round(2)
    cols["duplication_pct"] = (100 * d["duplication_rate"]).round(2)

# ---- 01 host removal --------------------------------------------------------
d = read_tsv(f"{D['D_HOST']}/host_removal_summary.tsv", index_col=0)
if d is not None:
    present["04_host_removal"] = set(d.index)
    cols["host_pct"] = pd.to_numeric(d["host_aln_rate_pct"], errors="coerce")
    cols["clean_read_pairs"] = pd.to_numeric(d["pairs_kept"], errors="coerce")

# ---- 02 metaphlan -----------------------------------------------------------
profs = sorted(glob.glob(f"{D['D_MPA']}/profiles/*_profile.tsv"))
if profs:
    cl, ns, db = {}, {}, set()
    for p in profs:
        s = os.path.basename(p)[: -len("_profile.tsv")]
        tot, n = 0.0, 0
        with open(p) as fh:
            for line in fh:
                if line.startswith("#"):
                    if line.startswith("#mpa_"):
                        db.add(line[1:].strip())
                    continue
                f = line.rstrip("\n").split("\t")
                name = f[0]
                if name.split("|")[-1].startswith("s__"):
                    try:
                        tot += float(f[2])
                        n += 1
                    except (IndexError, ValueError):
                        pass
        cl[s], ns[s] = round(tot, 4), n
    present["01_metaphlan"] = set(cl)
    cols["classified_pct"] = pd.Series(cl)
    cols["species_detected"] = pd.Series(ns)
    if db:
        print(f"  MetaPhlAn DB: {', '.join(sorted(db))}")
        if len(db) > 1:
            print("  *** 경고: 프로필마다 DB 버전이 다릅니다. 섞어서 비교하면 안 됩니다. ***")

# ---- 03 humann --------------------------------------------------------------
hum = sorted(glob.glob(f"{D['D_HUMANN']}/humann/*/*_pathabundance.tsv"))
if hum:
    un = {}
    for p in hum:
        s = os.path.basename(p)[: -len("_pathabundance.tsv")]
        tot = unm = 0.0
        with open(p) as fh:
            fh.readline()
            for line in fh:
                f = line.rstrip("\n").split("\t")
                if len(f) < 2 or "|" in f[0]:
                    continue
                try:
                    v = float(f[1])
                except ValueError:
                    continue
                tot += v
                if f[0].startswith("UNMAPPED") or f[0].startswith("UNINTEGRATED"):
                    unm += v
        un[s] = round(100 * unm / tot, 2) if tot else float("nan")
    present["02_humann"] = set(un)
    cols["humann_unmapped_pct"] = pd.Series(un)

d = read_tsv(f"{D['D_HUMANN']}/timing.tsv", index_col=0)
if d is not None and "seconds" in d.columns:
    cols["humann_seconds"] = d["seconds"]

# ---- 05 / 06 DIAMOND --------------------------------------------------------
for step, key, tag in (("04_CARD_ARG", "D_ARG", "ARG"), ("05_VFDB_VF", "D_VF", "VF")):
    done = sorted(glob.glob(f"{D[key]}/diamond/*.done"))
    if not done:
        continue
    samples = [os.path.basename(p)[:-5] for p in done]
    present[step] = set(samples)
    hits = {}
    for s in samples:
        n = 0
        for r in (1, 2):
            f = f"{D[key]}/diamond/{s}_R{r}.tsv"
            if os.path.exists(f):
                with open(f) as fh:
                    n += sum(1 for _ in fh)
        hits[s] = n
    cols[f"{tag}_raw_hits"] = pd.Series(hits)

# ---- 07 microbecensus -------------------------------------------------------
d = read_tsv(f"{D['D_MC']}/microbecensus_summary.tsv", index_col=0)
if d is not None:
    present["06_microbecensus"] = set(d.index)
    cols["avg_genome_size_bp"] = pd.to_numeric(d["average_genome_size"], errors="coerce").round(0)
    cols["genome_equivalents"] = pd.to_numeric(d["genome_equivalents"], errors="coerce").round(2)

# ---- 08 percell -------------------------------------------------------------
d = read_tsv(f"{D['D_PERCELL']}/tables/sample_summary.tsv", index_col=0)
if d is not None:
    present["07_percell"] = set(d.index)
    for c in ("ARG_rpkm_total", "VF_rpkm_total", "ARG_per_cell", "VF_per_cell"):
        if c in d.columns:
            cols[c] = d[c]

if not cols:
    sys.exit("ERROR: 모을 결과가 없습니다. 먼저 단계들을 돌리세요.")

# ---- 합치기 -----------------------------------------------------------------
summary = pd.DataFrame(cols)
summary = summary.reindex(sorted(summary.index))
summary.to_csv(f"{OUT}/pipeline_summary.tsv", sep="\t", index_label="sample")
print(f"\n  -> pipeline_summary.tsv  ({summary.shape[0]} samples x {summary.shape[1]} 지표)")

# ---- 단계별 완료 현황 --------------------------------------------------------
all_samples = set().union(*present.values()) if present else set()
rows = []
order = ["03_fastp", "04_host_removal", "01_metaphlan", "02_humann",
         "04_CARD_ARG", "05_VFDB_VF", "06_microbecensus", "07_percell"]
for step in order:
    if step not in present:
        rows.append({"step": step, "done": 0, "missing": len(all_samples),
                     "missing_samples": "(단계를 안 돌림)"})
        continue
    miss = sorted(all_samples - present[step])
    rows.append({"step": step, "done": len(present[step]), "missing": len(miss),
                 "missing_samples": ",".join(miss[:20]) + (" ..." if len(miss) > 20 else "")})
comp = pd.DataFrame(rows)
comp.to_csv(f"{OUT}/step_completeness.tsv", sep="\t", index=False)
print(f"  -> step_completeness.tsv\n")
print(comp[["step", "done", "missing"]].to_string(index=False))

# ---- 04 병합표 존재 확인 -----------------------------------------------------
merged = sorted(os.path.basename(p) for p in glob.glob(f"{D['D_MERGE']}/tables/*.tsv"))
print(f"\n  03_merge 산출 표: {len(merged)}개"
      + (f" ({', '.join(merged[:6])}{' ...' if len(merged) > 6 else ''})" if merged else " — 아직 없음"))

# ---- 경고 -------------------------------------------------------------------
print("\n점검 (기준은 WARN_* 환경변수로 바꿀 수 있습니다. 자동 제외는 하지 않습니다)")
warned = False


def warn(cond_series, msg):
    global warned
    if cond_series is None:
        return
    bad = sorted(cond_series[cond_series].index)
    if bad:
        warned = True
        print(f"  [{len(bad)}개] {msg}")
        print(f"          {', '.join(bad[:15])}{' ...' if len(bad) > 15 else ''}")


if "clean_read_pairs" in summary:
    warn(summary["clean_read_pairs"] < MIN_READS,
         f"숙주 제거 후 리드쌍 < {MIN_READS:,.0f} — 깊이가 얕습니다")
if "classified_pct" in summary:
    warn(summary["classified_pct"] < MIN_CLASSIFIED,
         f"분류된 비율 < {MIN_CLASSIFIED}% — 숙주·사료 DNA 가 지배하거나 DB 밖 균입니다")
if "humann_unmapped_pct" in summary:
    warn(summary["humann_unmapped_pct"] > MAX_UNMAPPED,
         f"HUMAnN UNMAPPED > {MAX_UNMAPPED}% — 기능 프로필이 얕습니다")
if "host_pct" in summary:
    warn(summary["host_pct"] > 90, "숙주 비율 > 90% — 세균 리드가 거의 없습니다")

for step in order:
    if step in present and len(all_samples - present[step]) > 0:
        warned = True

if not warned:
    print("  문제 없음 — 모든 샘플이 모든 단계를 통과했고 기준에 걸리는 값도 없습니다")

print(f"\n요약표: {OUT}/pipeline_summary.tsv")
