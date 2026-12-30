#!/usr/bin/env python3
"""컨티그 길이 필터 + 이름 정리.

조립기가 내놓은 FASTA 에서 MIN_CONTIG 미만을 버리고, 남은 컨티그 이름 앞에
샘플명을 붙인다. 하류(유전자 예측·binning·plasmid/virus 분류)에서 여러 샘플의
컨티그가 한 파일에 섞여도 출처를 알 수 있어야 하기 때문이다.

사용: python3 -I contig_filter.py <입력.fa[.gz]> <출력.fa> <샘플명> <최소길이>

쓰다 만 파일을 다음 실행이 "완료"로 오해하지 않도록 .tmp 에 쓰고 마지막에
os.replace 로 바꾼다 (원자적 교체).
"""
import sys
import gzip
import os


def main() -> int:
    if len(sys.argv) != 5:
        print(__doc__, file=sys.stderr)
        return 2
    src, dst, sample, minlen = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4])

    op = gzip.open if src.endswith(".gz") else open
    kept = dropped = 0
    name = None
    seq: list[str] = []

    with open(dst + ".tmp", "w") as out:

        def flush() -> None:
            nonlocal kept, dropped, name, seq
            if name is None:
                return
            s = "".join(seq)
            if len(s) >= minlen:
                kept += 1
                out.write(f">{sample}_{name}\n")
                for i in range(0, len(s), 60):
                    out.write(s[i:i + 60] + "\n")
            else:
                dropped += 1

        with op(src, "rt") as fh:
            for line in fh:
                line = line.rstrip("\n")
                if line.startswith(">"):
                    flush()
                    # 공백 뒤 설명은 버린다 (bowtie2·prodigal 이 거기서 이름을 자른다)
                    name, seq = line[1:].split()[0], []
                else:
                    seq.append(line)
        flush()

    os.replace(dst + ".tmp", dst)
    print(f"{kept} kept, {dropped} dropped (<{minlen}bp)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
