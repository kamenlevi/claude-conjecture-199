"""Own reconstruction of the fixer's pooled stratified exact test with ORTHOLOG-FAMILY strata:
ORF -> family via the saved MAFFT alignments (match on genome + ungapped masked protein), singleton ORFs are their own stratum.
Also recompute the low-GC control totals with the correct filter (non-clade, GC <= clade max)."""
import csv, sys, importlib.util
from collections import defaultdict
from fractions import Fraction
from math import comb
from pathlib import Path
import pandas as pd
from Bio import SeqIO
B = Path("/Users/kamen/.gemini/antigravity/scratch/conjecture-199")
D = B / "audit/fix/results/"
spec = importlib.util.spec_from_file_location("s02", B / "scripts/02_codon_meaning_and_controls.py"); s02 = importlib.util.module_from_spec(spec); spec.loader.exec_module(s02)
MASK4 = {"CAG", "CAA", "GAG", "GAA"}; T = s02.CODON_TABLE_11
def aa4(nt): return "".join("X" if nt[i:i+3] in MASK4 else T.get(nt[i:i+3], "X") for i in range(0, len(nt) - 2, 3))
# family membership from saved alignments: (genome, masked protein) -> og
fam = {}
for aln in sorted((B / "results/ortholog_alns").glob("og_*.aln.faa")):
    for r in SeqIO.parse(aln, "fasta"): fam[(r.id, str(r.seq).replace("-", ""))] = aln.stem.split(".")[0]
orf_fam = {}
for f in sorted((B / "data/clade").glob("*.fna")):
    for oid, nt, am, ad in s02.extract_orfs_from_fna(f, code4=False, min_aa=60):
        orf_fam[oid] = fam.get((f.stem, aa4(nt)))
print("clade ORFs:", len(orf_fam), "| in a family:", sum(v is not None for v in orf_fam.values()))
df = pd.read_csv(D / "r1_persite.tsv.gz", sep="\t"); cl = df[df.group == "clade"]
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
for t, (nh, fr) in {"T80": (3, .8), "T90": (5, .9), "T100": (5, 1.0)}.items():
    d = cl[(cl.n_hom >= nh) & (cl.frac >= fr - 1e-12) & cl.codon.isin(["CAG", "CAA"]) & cl.top_aa.isin(["E", "Q"])]
    S = defaultdict(lambda: [0, 0, 0, 0])
    for r in d.itertuples():
        key = orf_fam.get(r.orf) or r.orf
        S[key][(0 if r.codon == "CAG" else 2) + (0 if r.top_aa == "E" else 1)] += 1
    print(f"pooled {t}: strata={len(S)}  p(family strata)={strat_p(list(S.values())):.2e}")
print("(report: T100 9.1e-10, T80 1.0e-16)")
# low-GC controls, correct filter
gs = pd.read_csv(D / "r1_genome_stats.tsv", sep="\t"); cmax = gs[gs.group == "clade"].gc.max()
low = gs[(gs.group != "clade") & (gs.gc <= cmax + 1e-9)].genome.tolist()
cdf = pd.read_csv(D / "r1_codon_meaning_all_genomes.tsv", sep="\t"); cdf = cdf[cdf.genome.isin(low)]
print("low-GC controls:", len(low), "| T80 CAG", cdf.T80_CAG_E.sum(), "E /", cdf.T80_CAG_Q.sum(), "Q | T100 CAG", cdf.T100_CAG_E.sum(), "E /", cdf.T100_CAG_Q.sum(), "Q   (report: 111/1705 and 18/879)")
