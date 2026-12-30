"""08  ARG·VF 정량 — RPKM 과 세포당 카피 수(copies/cell)

04_CARD_ARG / 05_VFDB_VF 의 DIAMOND hit 을 모아 feature x 샘플 표로 만든다.

두 단위를 모두 낸다.
  RPKM        — MicrobeCensus 없이 바로 나온다. 빠른 스크리닝용.
                RPKM = hit리드수 / (slen_aa*3/1000 kb) / (2*nreads/1e6 백만리드)
                분모에 숙주·사료 유래 리드가 남아 있으면 과소평가된다.
  copies/cell — 06_microbecensus 가 끝나야 나온다. 보고용 주 단위.
                리드마다 기여 = 정렬길이(aa)/참조길이(aa) → 참조별 합 / GE

hit 필터 (두 단위 공통)
  - 정렬 길이 >= MIN_AA (기본 25 aa)
  - 리드(qseqid)당 bitscore 최고 hit 1개만  ← R1·R2 를 합칠 때 중복 제거
  - ARG 는 제외 ARO 4개 (아래 EXCLUDE_ARO 주석 참고)

입력
  04_CARD_ARG/diamond/<S>_R{1,2}.tsv , <S>.nreads , <S>.done
  05_VFDB_VF/diamond/<S>_R{1,2}.tsv  , <S>.nreads , <S>.done
  06_microbecensus/microbecensus_summary.tsv        (있으면 copies/cell 도 계산)
  CARD aro_index.tsv, VFDB .faa                     (주석)

출력 (07_percell/tables/)
  rpkm_arg_aro.tsv      rpkm_arg_class.tsv      rpkm_vf_gene.tsv      rpkm_vf_category.tsv
  percell_arg_aro.tsv   percell_arg_class.tsv   percell_vf_gene.tsv   percell_vf_category.tsv
  sample_summary.tsv    샘플별 리드쌍·GE·총 ARG/VF (두 단위)

실행: bash 01_Read_based/07_percell/07_percell.sh
"""
import os
import re
import sys
import glob
from concurrent.futures import ProcessPoolExecutor

import pandas as pd

# ---- 환경에서 받는 값 (07_percell.sh 가 export 한다) -------------------------
D_ARG = os.environ["D_ARG"]
D_VF = os.environ["D_VF"]
D_MC = os.environ["D_MC"]
OUT = os.environ["OUT_TABLES"]
CARD_ARO_INDEX = os.environ["CARD_ARO_INDEX"]
VFDB_FAA = os.environ["VFDB_FAA"]
MIN_AA = int(os.environ.get("MIN_AA", "25"))
NPROC = int(os.environ.get("AGG_PROC", "8"))

# 집계에서 제외할 ARO — config.sh 의 EXCLUDE_ARO 에서 온다 (공백 구분).
#   비우면 아무것도 빼지 않는다. 기본값과 그 이유는 config.sh 주석 참고.
EXCLUDE_ARO = set(os.environ.get("EXCLUDE_ARO", "").split())

os.makedirs(OUT, exist_ok=True)

# DIAMOND outfmt 6 열 순서 (lib/diamond_reads.sh 와 반드시 같아야 함):
#   0 qseqid  1 sseqid  2 pident  3 length  4 evalue  5 bitscore  6 slen
USECOLS = [0, 1, 3, 5, 6]
NAMES = ["q", "sseqid", "length", "bitscore", "slen"]


def _read_hits(files):
    """R1·R2 hit 을 읽어 리드당 최고 bitscore 1개로 거른다."""
    frames = []
    for f in files:
        if not os.path.exists(f) or os.path.getsize(f) == 0:
            continue
        h = pd.read_csv(f, sep="\t", header=None, usecols=USECOLS, names=NAMES)
        h = h[h.length >= MIN_AA]
        # 같은 리드가 R1 과 R2 양쪽에 잡힐 수 있다. 합친 뒤 한 번 더 거르므로
        # 여기서는 파일 안에서만 정리한다.
        frames.append(h)
    if not frames:
        return pd.DataFrame(columns=NAMES)
    h = pd.concat(frames, ignore_index=True)
    # 리드쌍 단위로 1회만 세려면 R1/R2 를 합친 상태에서 qseqid 로 거른다.
    # (bowtie2 단계에서 -n 을 줘서 R1·R2 의 이름이 같다)
    return h.sort_values("bitscore", ascending=False).drop_duplicates("q")


def _per_sample(args):
    """샘플 하나: 참조별 depth 합(copies 분자)과 hit 리드 수, slen 을 돌려준다."""
    sample, d_dir, key_is_aro = args
    files = [os.path.join(d_dir, f"{sample}_R{r}.tsv") for r in (1, 2)]
    h = _read_hits(files)
    if h.empty:
        empty = pd.Series(dtype=float)
        return sample, empty, pd.Series(dtype=float), pd.Series(dtype=float)
    if key_is_aro:
        h = h.assign(k=h.sseqid.str.extract(r"(ARO:\d+)")[0])
        h = h[h.k.notna() & ~h.k.isin(EXCLUDE_ARO)]
        if h.empty:
            empty = pd.Series(dtype=float)
            return sample, empty, pd.Series(dtype=float), pd.Series(dtype=float)
    else:
        h = h.assign(k=h.sseqid)
    h = h.assign(d=h.length / h.slen)
    depth = h.groupby("k", observed=True).d.sum()
    nhit = h.groupby("k", observed=True).size().astype(float)
    # 참조 길이는 feature 당 하나로 모은다 (RPKM 의 kb 분모)
    slen = h.groupby("k", observed=True).slen.max().astype(float)
    return sample, depth, nhit, slen


def collect(d_dir, key_is_aro, label):
    """한 DB(ARG 또는 VF)의 전 샘플을 모은다."""
    samples = sorted(
        os.path.basename(p)[:-5] for p in glob.glob(os.path.join(d_dir, "*.done"))
    )
    if not samples:
        print(f"  [{label}] .done 이 없습니다 — 건너뜁니다 ({d_dir})")
        return None
    print(f"  [{label}] {len(samples)} samples")
    with ProcessPoolExecutor(NPROC) as ex:
        res = list(ex.map(_per_sample, [(s, d_dir, key_is_aro) for s in samples]))

    depth = pd.DataFrame({s: d for s, d, _, _ in res}).reindex(columns=samples).fillna(0.0)
    nhit = pd.DataFrame({s: n for s, _, n, _ in res}).reindex(columns=samples).fillna(0.0)
    # slen 은 샘플마다 같아야 정상이다. 최대값으로 하나 고른다.
    slen = pd.concat([s_ for _, _, _, s_ in res], axis=1).max(axis=1)

    nreads = {}
    for s in samples:
        p = os.path.join(d_dir, f"{s}.nreads")
        try:
            nreads[s] = float(open(p).read().strip())
        except (OSError, ValueError):
            nreads[s] = float("nan")
    return {
        "samples": samples,
        "depth": depth,
        "nhit": nhit,
        "slen": slen.reindex(depth.index),
        "nreads": pd.Series(nreads),
    }


def to_rpkm(c):
    """RPKM = hit리드 / (slen_aa*3/1000) / (2*nreads/1e6)

    slen 은 아미노산 길이라 염기로는 *3. 리드쌍이므로 리드 수는 2*nreads.
    """
    kb = (c["slen"] * 3.0 / 1000.0).replace(0, pd.NA)
    mreads = (2.0 * c["nreads"] / 1e6).replace(0, pd.NA)
    return c["nhit"].div(kb, axis=0).div(mreads, axis=1)


def to_percell(c, ge):
    """copies/cell = sum(정렬길이/참조길이) / genome equivalents"""
    common = [s for s in c["depth"].columns if s in ge.index]
    if not common:
        return None
    return c["depth"][common].div(ge[common], axis=1)


# ---- 주석 -------------------------------------------------------------------
def card_annot(index):
    aro = (
        pd.read_csv(CARD_ARO_INDEX, sep="\t")
        .drop_duplicates("ARO Accession")
        .set_index("ARO Accession")
    )
    gene = aro["CARD Short Name"].reindex(index)
    dc = aro["Drug Class"].reindex(index).fillna("unknown")
    return gene, dc


def vf_annot():
    """VFDB .faa 헤더에서 유전자명·VF·범주를 뽑는다.

    헤더 예:
      >VFG000001(gb|NP_123) (plcN) phospholipase C [PlcN (VF0001) - Toxin (VFC0235)] [...]
    """
    pat = re.compile(
        r"^>(\S+?)\(([^)]*)\) \(([^)]*)\) (.*?) \[(.*) \((VF\d+|PIG\d+)\) - (.*?) \((VFC\d+)\)\] \[(.*)\]$"
    )
    rows = []
    with open(VFDB_FAA, encoding="latin-1") as fh:
        for line in fh:
            if not line.startswith(">"):
                continue
            m = pat.match(line.rstrip("\n"))
            sid = line[1:].split()[0]
            if m:
                rows.append((sid, m[3], m[5], m[6], m[7]))
            else:
                rows.append((sid, "", "unparsed", "NA", "Unparsed"))
    a = pd.DataFrame(rows, columns=["sseqid", "gene", "vf", "vf_id", "category"])
    a = a.drop_duplicates("sseqid").set_index("sseqid")
    a["gene_label"] = a.gene + " | " + a.vf + " (" + a.vf_id + ")"
    n_bad = int((a.vf == "unparsed").sum())
    if n_bad:
        print(f"  [VF 주석] 헤더 해석 실패 {n_bad} / {len(a)} 서열 (Unparsed 로 모음)")
    return a


def write_arg(tab, unit):
    gene, dc = card_annot(tab.index)
    tab.assign(gene=gene, drug_class=dc).round(6).to_csv(
        f"{OUT}/{unit}_arg_aro.tsv", sep="\t", index_label="aro"
    )
    # 한 ARO 가 여러 약물 계열에 걸리면 각 계열에 모두 더한다 (중복 계산 의도적).
    # 계열별 "이 계열에 쓸 수 있는 내성의 총량"을 보려는 것이라 이렇게 한다.
    pairs = [
        (c.strip().replace(" antibiotic", ""), a)
        for a, k in dc.items()
        for c in str(k).split(";")
    ]
    m = pd.DataFrame(pairs, columns=["cls", "aro"])
    cls = pd.DataFrame(
        {c: tab.loc[[i for i in ids if i in tab.index]].sum() for c, ids in m.groupby("cls").aro}
    ).T
    cls.round(6).to_csv(f"{OUT}/{unit}_arg_class.tsv", sep="\t", index_label="drug_class")
    print(f"  -> {unit}_arg_aro.tsv ({tab.shape[0]} ARO), {unit}_arg_class.tsv ({cls.shape[0]} class)")


def write_vf(tab, unit, va):
    g = tab.groupby(va.gene_label.reindex(tab.index), observed=True).sum().round(6)
    g.to_csv(f"{OUT}/{unit}_vf_gene.tsv", sep="\t", index_label="gene")
    c = tab.groupby(va.category.reindex(tab.index), observed=True).sum().round(6)
    c.to_csv(f"{OUT}/{unit}_vf_category.tsv", sep="\t", index_label="category")
    print(f"  -> {unit}_vf_gene.tsv ({g.shape[0]} gene), {unit}_vf_category.tsv ({c.shape[0]} category)")


def main():
    # 무엇을 뺐는지 로그에 남긴다. 조용히 달라지면 나중에 숫자를 설명할 수 없다.
    print(f"필터: 정렬 >= {MIN_AA} aa, 리드당 bitscore 최고 1개")
    print(f"제외 ARO ({len(EXCLUDE_ARO)}개): {' '.join(sorted(EXCLUDE_ARO)) or '(없음)'}")
    print("ARG hit 수집")
    arg = collect(os.path.join(D_ARG, "diamond"), True, "ARG")
    print("VF hit 수집")
    vf = collect(os.path.join(D_VF, "diamond"), False, "VF")
    if arg is None and vf is None:
        sys.exit("ERROR: 04_CARD_ARG / 05_VFDB_VF 결과가 없습니다. 먼저 그 단계를 돌리세요.")

    va = vf_annot() if vf is not None else None

    # ---- RPKM (MicrobeCensus 없이 바로) ----
    print("RPKM 계산")
    if arg is not None:
        write_arg(to_rpkm(arg), "rpkm")
    if vf is not None:
        write_vf(to_rpkm(vf), "rpkm", va)

    # ---- copies/cell (GE 가 있을 때만) ----
    mc_path = os.path.join(D_MC, "microbecensus_summary.tsv")
    ge = None
    if os.path.exists(mc_path):
        mc = pd.read_csv(mc_path, sep="\t", index_col=0)
        ge = pd.to_numeric(mc["genome_equivalents"], errors="coerce").dropna()
        print(f"copies/cell 계산 — GE {len(ge)} samples")
        arg_pc = to_percell(arg, ge) if arg is not None else None
        vf_pc = to_percell(vf, ge) if vf is not None else None
        if arg_pc is not None:
            write_arg(arg_pc, "percell")
        if vf_pc is not None:
            write_vf(vf_pc, "percell", va)
    else:
        arg_pc = vf_pc = None
        print(f"copies/cell 건너뜀 — {mc_path} 가 없습니다 (06_microbecensus 를 돌리면 생깁니다)")

    # ---- 샘플 요약 ----
    cols = {}
    if arg is not None:
        cols["read_pairs"] = arg["nreads"]
        cols["ARG_hit_reads"] = arg["nhit"].sum()
        cols["ARG_rpkm_total"] = to_rpkm(arg).sum()
    if vf is not None:
        cols.setdefault("read_pairs", vf["nreads"])
        cols["VF_hit_reads"] = vf["nhit"].sum()
        cols["VF_rpkm_total"] = to_rpkm(vf).sum()
    if ge is not None:
        cols["GE"] = ge
        if arg_pc is not None:
            cols["ARG_per_cell"] = arg_pc.sum()
        if vf_pc is not None:
            cols["VF_per_cell"] = vf_pc.sum()
    sm = pd.DataFrame(cols)
    sm.round(5).to_csv(f"{OUT}/sample_summary.tsv", sep="\t", index_label="sample")
    print(f"  -> sample_summary.tsv ({sm.shape[0]} samples)")
    with pd.option_context("display.width", 140):
        print(sm.describe().round(3).to_string())


if __name__ == "__main__":
    main()
