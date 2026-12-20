#!/usr/bin/env python3
"""Screening checks on Antigravity's existing outputs (no realignment, seconds of CPU).
Reads only; writes nothing outside audit/screening/.
  1. Threshold sensitivity (T80/T90/T100), per-genome and leave-one-genome-out for the clade.
  2. Expected number of CAG codons at Q-invariant sites if CAG were Gln (from genome CAG:CAA usage).
  3. Which threshold reproduces the reported control drift numbers (6/14, 0.037 vs 0.016).
  4. Group membership of the 14 'archaeal/DPANN' controls (from FASTA headers).
  5. D-arm (Sprinzl 8-26) identity of AP040136 tRNA(CUG) vs every other AP040136 tRNA.
  6. Top-5 exchange partners of CAG vs GAG in 03b JSON.
"""
import json
from pathlib import Path

import pandas as pd
from scipy import stats

B = Path("/Users/kamen/.gemini/antigravity/scratch/conjecture-199")
df = pd.read_csv(B / "results/02_codon_meaning_all_genomes.tsv", sep="\t")
cl = df[df.group == "clade"]


def fisher(sub, t):
    a, b = sub[f"{t}_CAG_E"].sum(), sub[f"{t}_CAG_Q"].sum()
    c, d = sub[f"{t}_CAA_E"].sum(), sub[f"{t}_CAA_Q"].sum()
    o, p = stats.fisher_exact([[a, b], [c, d]])
    return a, b, sub[f"{t}_CAG_tot"].sum(), c, d, sub[f"{t}_CAA_tot"].sum(), o, p


print("== 1. Clade pooled, by threshold")
for t in ["T80", "T90", "T100"]:
    a, b, at, c, d, ct, o, p = fisher(cl, t)
    print(f"  {t}: CAG {a}E/{b}Q of {at} invariant | CAA {c}E/{d}Q of {ct} | OR={o:.1f} p={p:.2e}")
print("== 1b. Per genome (T80 / T100)")
for _, r in cl.iterrows():
    s = []
    for t in ["T80", "T100"]:
        o, p = stats.fisher_exact([[r[f"{t}_CAG_E"], r[f"{t}_CAG_Q"]], [r[f"{t}_CAA_E"], r[f"{t}_CAA_Q"]]])
        s.append(f"{t} CAG {r[f'{t}_CAG_E']}E/{r[f'{t}_CAG_Q']}Q CAA {r[f'{t}_CAA_E']}E/{r[f'{t}_CAA_Q']}Q p={p:.2g}")
    print(f"  {r.genome:12s} " + " | ".join(s))
print("== 1c. Leave one clade genome out (T100)")
for g in cl.genome:
    a, b, at, c, d, ct, o, p = fisher(cl[cl.genome != g], "T100")
    print(f"  without {g:12s}: CAG {a}E/{b}Q, CAA {c}E/{d}Q, p={p:.2e}")

print("== 2. Expected CAG at Q-invariant sites if CAG meant Gln")
for t in ["T80", "T100"]:
    exp = 0.0
    obs = 0
    for _, r in cl.iterrows():
        frac_cag = r.tot_CAG / (r.tot_CAG + r.tot_CAA)
        nq = r[f"{t}_CAG_Q"] + r[f"{t}_CAA_Q"]  # all Q-invariant sites encoded by CAG or CAA
        exp += nq * frac_cag
        obs += r[f"{t}_CAG_Q"]
    print(f"  {t}: observed CAG at Q-invariant sites = {obs}, expected from CAG:CAA usage ~ {exp:.1f}")
for _, r in cl.iterrows():
    print(f"  {r.genome:12s} genome-wide CAG={r.tot_CAG} CAA={r.tot_CAA} GAG={r.tot_GAG} GAA={r.tot_GAA} CAG share of CA[AG]={r.tot_CAG/(r.tot_CAG+r.tot_CAA):.3f}")

print("== 3. Control drift test (archaeal_dpann_ctrl group)")
ct_ = df[df.group == "archaeal_dpann_ctrl"]
for t in ["T80", "T90", "T100"]:
    nsig = (ct_[f"{t}_fisher_drift_p"] < 0.01).sum()
    cag_e, gag_e = ct_[f"{t}_CAG_E"].sum(), ct_[f"{t}_GAG_E"].sum()
    caa_e, gaa_e = ct_[f"{t}_CAA_E"].sum(), ct_[f"{t}_GAA_E"].sum()
    _, p = stats.fisher_exact([[cag_e, gag_e], [caa_e, gaa_e]], alternative="greater")
    print(f"  {t}: {nsig}/{len(ct_)} controls p<0.01; pooled CAG/GAG@E={cag_e/gag_e:.3f} vs CAA/GAA@E={caa_e/gaa_e:.3f}, p={p:.2e}; hits={list(ct_[ct_[f'{t}_fisher_drift_p']<0.01].genome)}")

print("== 4. Control identities (FASTA header of first record)")
for sub in ["controls", "ultra_reduced"]:
    for f in sorted((B / "data" / sub).glob("*.fna")):
        print(f"  {sub:13s} {f.stem:16s} {open(f).readline().strip()[:95]}")

print("== 5. D-arm 8-26 of AP040136 tRNA(CUG) vs all AP040136 tRNAs (crude: assumes pos1 = first nt of annotation + offset)")
from Bio import SeqIO
gb = SeqIO.read(B / "data/clade/AP040136.gbk", "genbank")
trnas = []
for f in gb.features:
    if f.type == "tRNA":
        trnas.append((f.qualifiers.get("product", [""])[0], int(f.location.start), str(f.extract(gb.seq)).upper()))
cug = [s for p, st, s in trnas if st == 72711][0][1:74]
d_cug = cug[7:26]
print(f"  CUG D-arm: {d_cug}")
res = []
for p, st, s in trnas:
    if st == 72711:
        continue
    # find best-identity 19-mer window in positions 4..14 of the tRNA (allows for leader offset)
    best = max(((sum(a == b for a, b in zip(d_cug, s[i:i + 19])), i) for i in range(0, 12)), key=lambda x: x[0])
    res.append((best[0], p, st, s[best[1]:best[1] + 19]))
for r in sorted(res, reverse=True)[:10]:
    print(f"  {r[0]:2d}/19  {r[1]:10s} @{r[2]:6d}  {r[3]}")

print("== 6. Exchange partners (03b JSON)")
ex = json.loads((B / "results/03b_pairwise_exchange_summary.json").read_text())
print("  CAG top5:", list(ex["CAG_partners"].items())[:5])
print("  GAG top6:", list(ex["GAG_partners"].items())[:6])
