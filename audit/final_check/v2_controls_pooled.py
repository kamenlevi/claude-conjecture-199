import csv, itertools
from fractions import Fraction
from math import comb
import pandas as pd
D = "/Users/kamen/.gemini/antigravity/scratch/conjecture-199/audit/fix/results/"
# (1) low-GC control totals, from the fixer's table, summed by me
rows = list(csv.DictReader(open(D + "r8_gc_matched_controls.tsv"), delimiter="\t"))
print("low-GC controls in table:", len(rows), "| bacteria:", sum(r["domain"] == "Bacteria" for r in rows))
for t in ("T80", "T100"):
    e = sum(int(r[f"{t}_CAG_E"]) for r in rows); q = sum(int(r[f"{t}_CAG_Q"]) for r in rows)
    print(f"  {t}: CAG {e} E / {q} Q   (report: T80 111/1705, T100 18/879)")
# (2) pooled four-sequence stratified exact, strata = (genome, ORF) -- an approximation of the fixer's ortholog-cluster strata
df = pd.read_csv(D + "r1_persite.tsv.gz", sep="\t"); cl = df[df.group == "clade"]
TIERS = {"T80": (3, .8), "T100": (5, 1.0)}
def strat_p(M):
    dist, obs, denom = {0: 1}, 0, 1
    for a, b, c, d in M:
        n1, n2, k = a + b, c + d, a + c
        if n1 == 0 or n2 == 0 or k == 0 or k == n1 + n2: continue
        w = {x: comb(n1, x) * comb(n2, k - x) for x in range(max(0, k - n2), min(n1, k) + 1)}
        new = {}
        for s, cs in dist.items():
            for x, wx in w.items(): new[s + x] = new.get(s + x, 0) + cs * wx
        dist, obs, denom = new, obs + a, denom * comb(n1 + n2, k)
    return float(Fraction(sum(v for s, v in dist.items() if s >= obs), denom))
for t, (nh, fr) in TIERS.items():
    d = cl[(cl.n_hom >= nh) & (cl.frac >= fr - 1e-12) & cl.codon.isin(["CAG", "CAA"]) & cl.top_aa.isin(["E", "Q"])]
    rows_ = {}
    for r in d.itertuples():
        v = rows_.setdefault((r.genome, r.orf), [0, 0, 0, 0]); v[(0 if r.codon == "CAG" else 2) + (0 if r.top_aa == "E" else 1)] += 1
    print(f"pooled {t}: strata={len(rows_)}  p(ORF strata)={strat_p(list(rows_.values())):.2e}   (report: T100 9.1e-10, T80 1.0e-16)")
