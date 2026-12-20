#!/usr/bin/env python3
"""Does each ultra-reduced control read UGA as Trp? Compare the length of the longest
stop-to-stop ORFs under code 11 (TGA = stop) and code 4 (TGA = Trp). A genome that uses
code 4 shows much longer ORFs, and more genome coverage, when TGA is not a stop."""
import sys
from pathlib import Path
B = Path("/Users/kamen/.gemini/antigravity/scratch/conjecture-199/data/ultra_reduced")
def rc(s): return s[::-1].translate(str.maketrans("ACGTN", "TGCAN"))
def orf_cov(seq, stops, min_aa=100):
    n = len(seq); cov = 0; lens = []
    for s in (seq, rc(seq)):
        for f in range(3):
            last = f
            for i in range(f, n - 2, 3):
                if s[i:i+3] in stops:
                    L = (i - last) // 3
                    if L >= min_aa: cov += 3 * L; lens.append(L)
                    last = i + 3
    lens.sort(reverse=True)
    return cov / (2 * n), (sum(lens[:50]) / 50 if len(lens) >= 50 else float("nan"))
for f in sorted(B.glob("*.fna")):
    seq = "".join(l.strip() for l in open(f) if not l.startswith(">")).upper()
    name = open(f).readline()[1:60].strip()
    c11, t11 = orf_cov(seq, {"TAA", "TAG", "TGA"})
    c4, t4 = orf_cov(seq, {"TAA", "TAG"})
    print(f"{f.stem:16s} {name:58s} cov11={c11:.3f} cov4={c4:.3f} ratio={c4/c11:.2f} | mean top50 ORF aa: code11={t11:.0f} code4={t4:.0f}")
