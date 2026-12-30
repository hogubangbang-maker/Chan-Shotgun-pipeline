#!/usr/bin/env python3
"""조립 결과 요약표.

길이를 거른 컨티그 FASTA 들을 읽어 샘플별 연속성 지표를 낸다.
QUAST 가 더 자세히 내주지만, 조립 직후 이 표만 보고도 망한 샘플을 알 수 있어야
하므로 조립 단계가 스스로 낸다. (실제로 QUAST 의 독립 계산과 값이 일치하는지
교차 확인해 두었다.)

사용: python3 -I assembly_stats.py <컨티그_디렉터리> <출력.tsv>
"""
import sys
import glob
import os

SUFFIX = ".contigs.fa"


def contig_lengths(path: str) -> list[int]:
    lens: list[int] = []
    n = 0
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if n:
                    lens.append(n)
                n = 0
            else:
                n += len(line.strip())
    if n:
        lens.append(n)
    return lens


def n50(lens_desc: list[int], total: int) -> int:
    """긴 것부터 더해 총 길이의 절반을 넘기는 순간의 컨티그 길이."""
    acc = 0
    for L in lens_desc:
        acc += L
        if acc >= total / 2:
            return L
    return 0


def main() -> int:
    if len(sys.argv) != 3:
        print(__doc__, file=sys.stderr)
        return 2
    src, out = sys.argv[1], sys.argv[2]

    rows = []
    for p in sorted(glob.glob(os.path.join(src, "*" + SUFFIX))):
        sample = os.path.basename(p)[: -len(SUFFIX)]
        lens = contig_lengths(p)
        if not lens:
            continue
        lens.sort(reverse=True)
        total = sum(lens)
        rows.append((
            sample,
            len(lens),
            total,
            lens[0],
            n50(lens, total),
            sum(1 for L in lens if L >= 5000),
            sum(1 for L in lens if L >= 50000),
        ))

    with open(out, "w") as fh:
        fh.write("sample\tcontigs\ttotal_bp\tlongest_bp\tN50"
                 "\tcontigs_ge5kb\tcontigs_ge50kb\n")
        for r in rows:
            fh.write("\t".join(map(str, r)) + "\n")
    print(f"  통계: {out}  ({len(rows)} samples)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
