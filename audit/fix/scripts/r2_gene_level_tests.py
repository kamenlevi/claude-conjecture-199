#!/usr/bin/env python3
"""R2 (+F7, F8). Replace the pooled per-site Fisher p-values by tests whose unit is the GENE / orthologous site.

Input : audit/fix/results/r1_persite.tsv.gz  (per-site table from the corrected rerun), results/ortholog_alns (OG alignments)
Output: audit/fix/results/r2_core_tests.tsv / .json, r2_antidrift.tsv, r2_control_groups.tsv

For the 4 clade sequences, a "gene cluster" is the ortholog family (OG, results/ortholog_alns/og_*.aln.faa) the ORF belongs to,
or the ORF itself if it is in no family; a site that is the same alignment column of the same OG and the same codon in
several clade genomes is ONE orthologous site. Statistics, per tier T80/T90/T100 (same site-calling rules as scripts/02):
  1. pooled site-level 2x2 Fisher (the original, assumes sites are independent)
  2. ortholog-collapsed Fisher (each orthologous site once)
  3. gene-stratified exact conditional test (CMH-type: within each gene cluster the CAG/CAA labels are exchangeable
     given the cluster's E/Q composition; exact distribution = convolution of hypergeometrics) + Mantel-Haenszel OR
  4. cluster bootstrap (B=10,000 resamples of gene clusters) 95% CI for the pooled odds ratio
"""
import importlib.util
import json
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd
from Bio import SeqIO
from scipy import stats

B = Path(__file__).resolve().parents[3]
R = B / "audit/fix/results"
TIERS = {"T80": (3, 0.80), "T90": (5, 0.90), "T100": (5, 1.00)}
NBOOT = 10000
rng = np.random.default_rng(199)


def load(modname, path):
    sp = importlib.util.spec_from_file_location(modname, B / path)
    m = importlib.util.module_from_spec(sp)
    sp.loader.exec_module(m)
    return m


s02 = load("s02", "scripts/02_codon_meaning_and_controls.py")
s03 = load("s03", "scripts/03_intraclade_substitution_test.py")

# ------------------------------------------------------------------ site table + tiers
sites = pd.read_csv(R / "r1_persite.tsv.gz", sep="\t")
sites["frac_exact"] = sites.top_n / sites.n_hom
for t, (mh, mf) in TIERS.items():
    sites[t] = (sites.n_hom >= mh) & (sites.frac_exact >= mf)

# ------------------------------------------------------------------ clade ORF -> ortholog family / alignment column
clade_files = sorted((B / "data/clade").glob("*.fna"))
nt2oid = {}
for f in clade_files:
    for oid, nt, _, _ in s02.extract_orfs_from_fna(f, code4=False, min_aa=60):
        nt2oid[(f.stem, nt)] = oid
by_mask = {}
for f in clade_files:
    for _, (nt, am, _) in s03.extract_orfs(f).items():
        by_mask[(f.stem, am)] = nt
orf_og = {}  # oid -> (og, [alignment column of each ORF aa position])
for aln in sorted((B / "results/ortholog_alns").glob("og_*.aln.faa")):
    for rec in SeqIO.parse(aln, "fasta"):
        a = str(rec.seq)
        nt = by_mask[(rec.id, a.replace("-", ""))]
        oid = nt2oid[(rec.id, nt)]
        orf_og[oid] = (aln.name.split(".")[0], [i for i, ch in enumerate(a) if ch != "-"])
n_in_og = sum(1 for o in sites[sites.group == "clade"].orf.unique() if o in orf_og)
print(f"clade ORFs with sites: {sites[sites.group=='clade'].orf.nunique()}, of which in an ortholog family: {n_in_og}")


def annotate_clade(df):
    cl, key = [], []
    for orf, qpos, cod, gen in zip(df.orf, df.qpos, df.codon, df.genome):
        if orf in orf_og:
            og, cols = orf_og[orf]
            cl.append(og)
            key.append(f"{og}:{cols[qpos]}:{cod}")
        else:
            cl.append(orf)
            key.append(f"{orf}:{qpos}:{cod}")
    df = df.copy()
    df["cluster"], df["site_key"] = cl, key
    return df


# ------------------------------------------------------------------ helpers
def or_hat(a, b, c, d):
    return ((a + .5) * (d + .5)) / ((b + .5) * (c + .5))


def stratified_exact(M):
    """M: array (n_clusters x 4) of [cagE, cagQ, caaE, caaQ]. One-sided exact conditional p that CAG has more E than CAA."""
    pm = np.array([1.0])
    n_inf = 0
    obs, mh_num, mh_den = 0, 0.0, 0.0   # obs = CAG-at-E count in the informative clusters only
    for a, b, c, d in M:
        n_cag, n_caa, nE = a + b, c + d, a + c
        tot = n_cag + n_caa
        if n_cag == 0 or n_caa == 0 or nE == 0 or nE == tot:
            continue                    # cluster carries no information about the CAG-vs-CAA difference
        lo, hi = max(0, nE - n_caa), min(n_cag, nE)
        pmf = stats.hypergeom.pmf(np.arange(lo, hi + 1), tot, nE, n_cag)
        pm = np.convolve(pm, np.concatenate([np.zeros(lo), pmf]))
        n_inf += 1
        obs += a
        mh_num += a * d / tot
        mh_den += b * c / tot
    p = pm[int(obs):].sum() if int(obs) < len(pm) else 0.0
    return min(1.0, float(p)), (mh_num / mh_den if mh_den > 0 else np.inf), n_inf


def boot_or(M):
    n = len(M)
    idx = rng.integers(0, n, (NBOOT, n))
    S = M[idx].sum(axis=1)
    o = ((S[:, 0] + .5) * (S[:, 3] + .5)) / ((S[:, 1] + .5) * (S[:, 2] + .5))
    return np.percentile(o, 2.5), np.percentile(o, 97.5), float(np.mean(o <= 1))


def cluster_matrix(df, t):
    """rows = clusters, cols = [cagE, cagQ, caaE, caaQ] for sites passing tier t with top_aa in E/Q."""
    d = df[df[t] & df.codon.isin(["CAG", "CAA"]) & df.top_aa.isin(["E", "Q"])]
    g = d.groupby(["cluster", "codon", "top_aa"]).size().unstack(["codon", "top_aa"], fill_value=0)
    for col in [("CAG", "E"), ("CAG", "Q"), ("CAA", "E"), ("CAA", "Q")]:
        if col not in g.columns:
            g[col] = 0
    return g[[("CAG", "E"), ("CAG", "Q"), ("CAA", "E"), ("CAA", "Q")]].to_numpy()


# ------------------------------------------------------------------ 1. clade core tests
clade = annotate_clade(sites[sites.group == "clade"])
rows, js = [], {}
for t in TIERS:
    d = clade[clade[t] & clade.codon.isin(["CAG", "CAA"]) & clade.top_aa.isin(["E", "Q"])]
    cnt = lambda cod, aa: int(((d.codon == cod) & (d.top_aa == aa)).sum())
    a, b, c, dd = cnt("CAG", "E"), cnt("CAG", "Q"), cnt("CAA", "E"), cnt("CAA", "Q")
    o_pool, p_pool = stats.fisher_exact([[a, b], [c, dd]])
    rows.append(dict(tier=t, method="pooled sites (Fisher, assumes independent sites)", CAG_E=a, CAG_Q=b, CAA_E=c, CAA_Q=dd,
                     n_units=a + b + c + dd, OR=o_pool, ci_lo=np.nan, ci_hi=np.nan, p=p_pool))
    # ortholog-collapsed
    g = d.groupby(["site_key", "codon"]).top_aa.agg(lambda s: s.iloc[0] if s.nunique() == 1 else "mixed").reset_index()
    ca = lambda cod, aa: int(((g.codon == cod) & (g.top_aa == aa)).sum())
    a2, b2, c2, d2 = ca("CAG", "E"), ca("CAG", "Q"), ca("CAA", "E"), ca("CAA", "Q")
    n_mixed = int((g.top_aa == "mixed").sum())
    o2, p2 = stats.fisher_exact([[a2, b2], [c2, d2]])
    rows.append(dict(tier=t, method=f"ortholog-collapsed sites (Fisher; {n_mixed} mixed-call sites dropped)", CAG_E=a2, CAG_Q=b2, CAA_E=c2, CAA_Q=d2,
                     n_units=a2 + b2 + c2 + d2, OR=o2, ci_lo=np.nan, ci_hi=np.nan, p=p2))
    # gene-stratified exact + bootstrap
    M = cluster_matrix(clade, t)
    p_str, mh, n_inf = stratified_exact(M)
    lo, hi, pb = boot_or(M)
    rows.append(dict(tier=t, method="gene-stratified exact conditional test, one-sided (n_units = gene clusters); OR = Mantel-Haenszel",
                     CAG_E=a, CAG_Q=b, CAA_E=c, CAA_Q=dd, n_units=len(M), OR=mh, ci_lo=np.nan, ci_hi=np.nan, p=p_str))
    rows.append(dict(tier=t, method=f"gene-cluster bootstrap (B={NBOOT}); p = share of resamples with OR<=1",
                     CAG_E=a, CAG_Q=b, CAA_E=c, CAA_Q=dd, n_units=len(M), OR=or_hat(a, b, c, dd), ci_lo=lo, ci_hi=hi, p=pb))
    js[t] = dict(CAG_E=a, CAG_Q=b, CAA_E=c, CAA_Q=dd, n_sites=a + b + c + dd, n_gene_clusters=len(M),
                 pooled_OR=o_pool, pooled_p=p_pool,
                 collapsed=dict(CAG_E=a2, CAG_Q=b2, CAA_E=c2, CAA_Q=d2, n_sites=a2 + b2 + c2 + d2, n_mixed_dropped=n_mixed, OR=o2, p=p2),
                 stratified=dict(p=p_str, MH_OR=mh, n_informative_clusters=n_inf), bootstrap=dict(OR=or_hat(a, b, c, dd), ci_lo=lo, ci_hi=hi, share_OR_le_1=pb))
    # per-genome (T-tier), for the "same direction in all 4" statement
    pg = {}
    for gname, gd in d.groupby("genome"):
        cg = lambda cod, aa: int(((gd.codon == cod) & (gd.top_aa == aa)).sum())
        x = [cg("CAG", "E"), cg("CAG", "Q"), cg("CAA", "E"), cg("CAA", "Q")]
        pg[gname] = dict(CAG_E=x[0], CAG_Q=x[1], CAA_E=x[2], CAA_Q=x[3], fisher_p=stats.fisher_exact([[x[0], x[1]], [x[2], x[3]]])[1])
    js[t]["per_genome"] = pg
    # leave-one-genome-out
    lo_out = {}
    for gname in pg:
        dd_ = d[d.genome != gname]
        cg = lambda cod, aa: int(((dd_.codon == cod) & (dd_.top_aa == aa)).sum())
        x = [cg("CAG", "E"), cg("CAG", "Q"), cg("CAA", "E"), cg("CAA", "Q")]
        lo_out[gname] = dict(CAG_E=x[0], CAG_Q=x[1], CAA_E=x[2], CAA_Q=x[3], fisher_p=stats.fisher_exact([[x[0], x[1]], [x[2], x[3]]])[1])
    js[t]["leave_one_genome_out"] = lo_out
core = pd.DataFrame(rows)
core.to_csv(R / "r2_core_tests.tsv", sep="\t", index=False)
(R / "r2_core_tests.json").write_text(json.dumps(js, indent=2, default=float))
print(core.to_string(index=False, float_format=lambda x: f"{x:.3g}"))

# ------------------------------------------------------------------ 2. anti-drift expectation (F8) + calibration in controls
gs = pd.read_csv(R / "r1_genome_stats.tsv", sep="\t").set_index("genome")
ann = pd.read_csv(B / "audit/fix/tables/control_annotation.tsv", sep="\t").set_index("genome")
rows = []
for t in TIERS:
    for grp, genomes in [("clade", list(gs[gs.group == "clade"].index)),
                         ("ultra_reduced_ctrl", list(gs[gs.group == "ultra_reduced_ctrl"].index)),
                         ("archaeal_ctrl", [g for g in ann.index if ann.loc[g, "set"].startswith("archaeal") and ann.loc[g, "domain"] == "Archaea"]),
                         ("bacterial_ctrl_labelled_archaeal", [g for g in ann.index if ann.loc[g, "set"].startswith("archaeal") and ann.loc[g, "domain"] == "Bacteria"])]:
        d = sites[sites[t] & sites.genome.isin(genomes) & sites.codon.isin(["CAG", "CAA"]) & (sites.top_aa == "Q")]
        exp, obs, pbs = 0.0, 0, []
        for g in genomes:
            dg = d[d.genome == g]
            nq = len(dg)
            share = gs.loc[g, "tot_CAG"] / (gs.loc[g, "tot_CAG"] + gs.loc[g, "tot_CAA"])
            exp += nq * share
            obs += int((dg.codon == "CAG").sum())
            pbs.append((nq, share))
        # exact P(X <= obs) where X = sum of independent Binomial(nq_g, share_g)
        pm = np.array([1.0])
        for nq, sh in pbs:
            pm = np.convolve(pm, stats.binom.pmf(np.arange(nq + 1), nq, sh))
        rows.append(dict(tier=t, group=grp, n_genomes=len(genomes), n_Q_called_sites=int(sum(n for n, _ in pbs)),
                         CAG_at_Q_sites_observed=obs, CAG_at_Q_sites_expected_if_CAG_were_Gln=round(exp, 1),
                         obs_over_exp=round(obs / exp, 3) if exp else np.nan, p_obs_or_fewer=float(pm[:obs + 1].sum())))
anti = pd.DataFrame(rows)
anti.to_csv(R / "r2_antidrift.tsv", sep="\t", index=False)
print(anti.to_string(index=False))

# ------------------------------------------------------------------ 3. control groups, ORF-cluster bootstrap CI for CAG E/(E+Q)
cg_rows = []
groups = {
    "clade (4 sequences)": list(gs[gs.group == "clade"].index),
    "endosymbionts AT-rich (GC<30%: Nasuia, Zinderia, Carsonella, Sulcia)": [g for g in gs[gs.group == "ultra_reduced_ctrl"].index if gs.loc[g, "gc"] < 0.30],
    "endosymbionts GC-rich (Hodgkinia, Tremblaya)": [g for g in gs[gs.group == "ultra_reduced_ctrl"].index if gs.loc[g, "gc"] >= 0.30],
    "endosymbionts all 6": list(gs[gs.group == "ultra_reduced_ctrl"].index),
    "archaeal controls (9 archaea)": [g for g in ann.index if ann.loc[g, "set"].startswith("archaeal") and ann.loc[g, "domain"] == "Archaea"],
    "bacterial controls labelled 'archaeal/DPANN' (5 bacteria)": [g for g in ann.index if ann.loc[g, "set"].startswith("archaeal") and ann.loc[g, "domain"] == "Bacteria"],
    "all 14 labelled 'archaeal/DPANN'": [g for g in ann.index if ann.loc[g, "set"].startswith("archaeal")],
}
for t in ["T80", "T100"]:
    for gname, genomes in groups.items():
        for cod in ["CAG", "CAA"]:
            d = sites[sites[t] & sites.genome.isin(genomes) & (sites.codon == cod) & sites.top_aa.isin(["E", "Q"])].copy()
            if gname.startswith("clade"):
                d = annotate_clade(d)
            else:
                d["cluster"] = d.orf
            M = d.groupby(["cluster", "top_aa"]).size().unstack(fill_value=0).reindex(columns=["E", "Q"], fill_value=0).to_numpy()
            if len(M) == 0:
                continue
            idx = rng.integers(0, len(M), (NBOOT, len(M)))
            S = M[idx].sum(axis=1)
            fr = S[:, 0] / np.maximum(1, S.sum(axis=1))
            e, q = int(M[:, 0].sum()), int(M[:, 1].sum())
            cg_rows.append(dict(tier=t, group=gname, codon=cod, n_genomes=len(genomes), E=e, Q=q, frac_E=e / max(1, e + q),
                                ci_lo=np.percentile(fr, 2.5), ci_hi=np.percentile(fr, 97.5), n_clusters=len(M)))
cgdf = pd.DataFrame(cg_rows)
cgdf.to_csv(R / "r2_control_groups.tsv", sep="\t", index=False)
print(cgdf.to_string(index=False, float_format=lambda x: f"{x:.3g}"))
