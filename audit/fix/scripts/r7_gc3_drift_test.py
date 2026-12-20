#!/usr/bin/env python3
"""R7. Is the 'GC3 explains the drift-ratio false positives' claim supported?
Per control genome (14 labelled archaeal/DPANN + 6 endosymbionts; rerun table, correct genetic codes):
  GC3 (third-position G/C over all ORF codons), CAG share of CAG+CAA, GAG share of GAG+GAA, and the drift statistic of
  scripts/02: log2[(CAG@E / GAG@E) / (CAA@E / GAA@E)] at conserved Glu sites (0.5 pseudo-count), plus whether the original
  one-sided Fisher test fires (p<0.01). Spearman correlations with GC3 and with the codon shares; sensitivity at T80/T90/T100."""
import json
import numpy as np, pandas as pd
from pathlib import Path
from scipy import stats
B = Path(__file__).resolve().parents[3]; R = B/"audit/fix/results"
t = pd.read_csv(R/"r1_codon_meaning_all_genomes.tsv", sep="\t").set_index("genome")
g = pd.read_csv(R/"r1_genome_stats.tsv", sep="\t").set_index("genome")
ann = pd.read_csv(B/"audit/fix/tables/control_annotation.tsv", sep="\t").set_index("genome")
ctrl = [x for x in t.index if t.loc[x, "group"] != "clade"]
rows = []
for x in ctrl:
    r = dict(genome=x, group=t.loc[x, "group"], domain=ann.loc[x, "domain"], gc3=g.loc[x, "gc3"],
             CAG_share=g.loc[x, "tot_CAG"]/(g.loc[x, "tot_CAG"]+g.loc[x, "tot_CAA"]),
             GAG_share=g.loc[x, "tot_GAG"]/(g.loc[x, "tot_GAG"]+g.loc[x, "tot_GAA"]))
    for T in ["T80", "T90", "T100"]:
        a, b_, c, d = (t.loc[x, f"{T}_{k}_E"] for k in ["CAG", "GAG", "CAA", "GAA"])
        r[f"{T}_drift_log2"] = np.log2(((a+.5)/(b_+.5))/((c+.5)/(d+.5)))
        r[f"{T}_fires_p<0.01"] = bool(t.loc[x, f"{T}_fisher_drift_p"] < 0.01)
    rows.append(r)
df = pd.DataFrame(rows); df.to_csv(R/"r7_gc3_drift_table.tsv", sep="\t", index=False)
out = {"n_genomes": len(df)}
for T in ["T80", "T90", "T100"]:
    o = {}
    for sub, name in [(df, "all_20_controls"), (df[df.group == "archaeal_dpann_ctrl"], "14_labelled_archaeal_dpann"),
                      (df[(df.group == "archaeal_dpann_ctrl") & (df.domain == "Archaea")], "9_archaea")]:
        rho, p = stats.spearmanr(sub.gc3, sub[f"{T}_drift_log2"]); rho2, p2 = stats.spearmanr(sub.CAG_share, sub[f"{T}_drift_log2"])
        fires = sub[f"{T}_fires_p<0.01"]
        mw = stats.mannwhitneyu(sub.gc3[fires], sub.gc3[~fires]) if fires.any() and (~fires).any() else None
        o[name] = dict(n=len(sub), n_fire=int(fires.sum()), spearman_gc3_vs_drift=[rho, p], spearman_CAGshare_vs_drift=[rho2, p2],
                       mannwhitney_gc3_fire_vs_nofire_p=(mw.pvalue if mw else None),
                       median_gc3_fire=float(sub.gc3[fires].median()) if fires.any() else None,
                       median_gc3_nofire=float(sub.gc3[~fires].median()) if (~fires).any() else None)
    out[T] = o
# the 'fires' set at each threshold, with identities
out["fires_T80"] = list(df[df["T80_fires_p<0.01"] & (df.group == "archaeal_dpann_ctrl")].genome)
out["fires_T90"] = list(df[df["T90_fires_p<0.01"] & (df.group == "archaeal_dpann_ctrl")].genome)
out["fires_T90_domain"] = {x: ann.loc[x, "domain"] for x in out["fires_T90"]}
out["fires_T80_domain"] = {x: ann.loc[x, "domain"] for x in out["fires_T80"]}
# pooled 0.037 vs 0.016-type numbers at each threshold, 14 controls
pool = {}
for T in ["T80", "T90", "T100"]:
    s = t[t.group == "archaeal_dpann_ctrl"]
    cag, gag, caa, gaa = (int(s[f"{T}_{k}_E"].sum()) for k in ["CAG", "GAG", "CAA", "GAA"])
    pool[T] = dict(CAG_at_E=cag, GAG_at_E=gag, CAA_at_E=caa, GAA_at_E=gaa, ratio_CAG_GAG=cag/gag, ratio_CAA_GAA=caa/gaa,
                   pooled_fisher_p=stats.fisher_exact([[cag, gag], [caa, gaa]], alternative="greater")[1])
out["pooled_drift_14_controls"] = pool
(R/"r7_gc3_drift_summary.json").write_text(json.dumps(out, indent=2, default=float))
print(json.dumps(out, indent=1, default=float))
