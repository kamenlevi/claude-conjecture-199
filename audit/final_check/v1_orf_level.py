#!/usr/bin/env python3
"""Independent recomputation (own code) of the AP040136 gene-stratified exact test and the ORF-removal
worst cases, from audit/fix/results/r1_persite.tsv.gz. Tier rules re-implemented from the original
scripts/02 (T80: >=3 homologs, >=0.80; T90: >=5, >=0.90; T100: >=5, 1.00). Stratum = ORF.
One-sided test: P(sum of CAG-at-E counts >= observed | per-ORF margins), exact convolution of hypergeometrics."""
import gzip, itertools, sys
from fractions import Fraction
from math import comb
import pandas as pd
D = "/Users/kamen/.gemini/antigravity/scratch/conjecture-199/audit/fix/results/"
df = pd.read_csv(D + "r1_persite.tsv.gz", sep="\t")
ap = df[df.genome == "AP040136"]
TIERS = {"T80": (3, 0.80), "T90": (5, 0.90), "T100": (5, 1.00)}
def strat_p(M):
    # M rows: (cagE, cagQ, caaE, caaQ). One-sided exact p for sum cagE >= observed. Integer arithmetic.
    dist = {0: 1}; obs = 0; denom = 1             # obs = observed sum of CAG-at-E over INFORMATIVE strata only
    for a, b, c, d in M:
        n1, n2, k = a + b, c + d, a + c           # CAG sites, CAA sites, total E
        if n1 == 0 or n2 == 0 or k == 0 or k == n1 + n2:
            continue                              # uninformative stratum: constant under the null, drops out
        lo, hi = max(0, k - n2), min(n1, k)
        w = {x: comb(n1, x) * comb(n2, k - x) for x in range(lo, hi + 1)}
        tot = comb(n1 + n2, k)
        new = {}
        for s, cs in dist.items():
            for x, wx in w.items():
                new[s + x] = new.get(s + x, 0) + cs * wx
        dist = new; denom *= tot; obs += a
    return float(Fraction(sum(v for s, v in dist.items() if s >= obs), denom))
def table(tier):
    nh, fr = TIERS[tier]
    d = ap[(ap.n_hom >= nh) & (ap.frac >= fr - 1e-12) & ap.codon.isin(["CAG", "CAA"]) & ap.top_aa.isin(["E", "Q"])]
    rows = {}
    for r in d.itertuples():
        rows.setdefault(r.orf, [0, 0, 0, 0])
        i = (0 if r.codon == "CAG" else 2) + (0 if r.top_aa == "E" else 1)
        rows[r.orf][i] += 1
    return rows
for t in TIERS:
    rows = table(t); names = list(rows); M = [rows[n] for n in names]
    tot = [sum(m[i] for m in M) for i in range(4)]
    inf = [i for i, (a, b, c, d) in enumerate(M) if a + b > 0 and c + d > 0 and a + c > 0 and b + d > 0]
    p = strat_p(M)
    loo = max(strat_p(M[:i] + M[i+1:]) for i in range(len(M)))
    w3 = 0.0; n3 = 0
    for tr in itertools.combinations(inf, 3):
        pp = strat_p([m for i, m in enumerate(M) if i not in tr]); n3 += 1
        if pp > w3: w3 = pp
    print(f"{t}: CAG {tot[0]}E/{tot[1]}Q  CAA {tot[2]}E/{tot[3]}Q  ORFs={len(M)} informative={len(inf)}  strat p={p:.4e}  worst LOO={loo:.4e}  worst-of-triples={w3:.4e} ({n3} fits)")
