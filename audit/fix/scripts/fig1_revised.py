#!/usr/bin/env python3
"""Revised Figure 1 (supersedes figures/Fig1_conjecture_199_summary.* produced by scripts/05; the original is untouched).
Every plotted value is read from a result file written by an audit/fix script:
  A: r2_control_groups.tsv and r8_ap040136_glu_share.tsv (counts + cluster-bootstrap 95% CI), B: r6_exchange_descriptive.json, C: r1_codon_meaning_all_genomes.tsv
Panel B no longer shows observed/expected ratios (those were typed by hand in scripts/05 and have no generating code)."""
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

B = Path(__file__).resolve().parents[3]
R = B / "audit/fix/results"
OUT = B / "audit/fix/figures"
OUT.mkdir(exist_ok=True, parents=True)
cg = pd.read_csv(R / "r2_control_groups.tsv", sep="\t")
ex = json.loads((R / "r6_exchange_descriptive.json").read_text())
t1 = pd.read_csv(R / "r1_codon_meaning_all_genomes.tsv", sep="\t")
ann = pd.read_csv(B / "audit/fix/tables/control_annotation.tsv", sep="\t").set_index("genome")
COL = {"clade": "#d95f02", "endo": "#1b9e77", "arch": "#7570b3", "bact": "#8c8c8c"}

fig, ax = plt.subplots(1, 3, figsize=(18, 5.0), dpi=200, gridspec_kw={"width_ratios": [1.45, 1.0, 1.05]})

# ---- A
apg = pd.read_csv(R / "r8_ap040136_glu_share.tsv", sep="\t")
groups = [("AP040136", "AP040136\nalone", COL["clade"]),
          ("clade (4 sequences)", "Clade pooled\n(4 sequences)", COL["clade"]),
          ("endosymbionts all 6", "Endosymbionts\n<250 kb (6)", COL["endo"]),
          ("archaeal controls (9 archaea)", "Archaea\ncontrols (9)", COL["arch"]),
          ("bacterial controls labelled 'archaeal/DPANN' (5 bacteria)", "Bacteria in\n'archaeal' set (5)", COL["bact"])]
w = 0.38
for i, (key, lab, col) in enumerate(groups):
    for j, (cod, hatch) in enumerate([("CAG", None), ("CAA", "//")]):
        r = (apg[(apg.tier == "T100") & (apg.codon == cod)] if key == "AP040136" else cg[(cg.tier == "T100") & (cg.group == key) & (cg.codon == cod)]).iloc[0]
        x = i + (j - 0.5) * w
        ax[0].bar(x, 100 * r.frac_E, w, color=col, alpha=1.0 if cod == "CAG" else 0.45, hatch=hatch, edgecolor="k", lw=0.5)
        ax[0].errorbar(x, 100 * r.frac_E, yerr=[[100 * (r.frac_E - r.ci_lo)], [100 * (r.ci_hi - r.frac_E)]], color="k", lw=1, capsize=2)
        ax[0].text(x, 100 * r.ci_hi + 2, f"{cod}\n{int(r.E)}/{int(r.E + r.Q)}", ha="center", fontsize=7)
ax[0].set_xticks(range(len(groups)))
ax[0].set_xticklabels([g[1] for g in groups], fontsize=7.5)
ax[0].set_ylim(0, 125)
ax[0].set_yticks([0, 25, 50, 75, 100])
ax[0].set_ylabel("E / (E + Q) at 100%-invariant sites (%)\nlabel = E sites / (E + Q sites); bars: 95% CI over ORFs")
ax[0].set_title("A. CAG vs CAA at invariant Glu/Gln sites (T100)", fontweight="bold", fontsize=10)
ax[0].spines[["top", "right"]].set_visible(False)

# ---- B (descriptive; gene-level bootstrap over the 66 ortholog families)
p, ci = ex["point"], ex["gene_bootstrap_ci95"]
items = [("CAG exchanges\nwith CAA", "frac_CAG_exchanges_to_CAA", COL["clade"]), ("GAG exchanges\nwith GAA", "frac_GAG_exchanges_to_GAA", "#66a61e"),
         ("CAG exchanges\nwith Glu codons", "frac_CAG_exchanges_to_Glu", COL["clade"]), ("CAA exchanges\nwith Glu codons", "frac_CAA_exchanges_to_Glu", "#4a6fa5")]
for i, (lab, k, col) in enumerate(items):
    ax[1].bar(i, 100 * p[k], 0.6, color=col, alpha=0.85, edgecolor="k", lw=0.5)
    ax[1].errorbar(i, 100 * p[k], yerr=[[100 * (p[k] - ci[k][0])], [100 * (ci[k][1] - p[k])]], color="k", lw=1, capsize=3)
ax[1].set_xticks(range(len(items)))
ax[1].set_xticklabels([i[0] for i in items], fontsize=8)
ax[1].set_ylabel("% of the codon's cross-codon alignment partners")
ax[1].set_ylim(0, 27)
ax[1].set_title("B. Clade-internal co-alignment (descriptive)", fontweight="bold", fontsize=10)
idv = [v["pct"] for v in ex["identity_to_AP040136_over_aligned_unmasked_columns"].values()]
ax[1].text(0.5, 0.97, f"{ex['n_families']} ortholog families, {ex['n_families_in_all_4_sequences']} with all 4 sequences;\n"
           f"identity to AP040136 {min(idv):.0f}-{max(idv):.0f}%: pair counts are NOT\nmutation counts. Bars: 95% CI over families.",
           transform=ax[1].transAxes, ha="center", va="top", fontsize=7.5)
ax[1].spines[["top", "right"]].set_visible(False)

# ---- C
for _, r in t1.iterrows():
    e, q = r["T80_CAG_E"], r["T80_CAG_Q"]
    if e + q < 3:
        continue
    g = r["genome"]
    if r["group"] == "clade":
        col, mk, filled = COL["clade"], "o" if g == "AP040136" else "D", g == "AP040136"
    elif r["group"] == "ultra_reduced_ctrl":
        col, mk, filled = COL["endo"], "s", True
    else:
        col, mk, filled = (COL["arch"], "^", True) if ann.loc[g, "domain"] == "Archaea" else (COL["bact"], "v", True)
    ax[2].scatter(r["length_bp"] / 1e3, 100 * e / (e + q), c=col if filled else "white", edgecolors=col if not filled else "k",
                  marker=mk, s=55, linewidths=1.2 if not filled else 0.4, alpha=0.95)
ax[2].set_xscale("log")
ax[2].set_xlabel("Sequence length (kb, log scale)")
ax[2].set_ylabel("CAG: E / (E + Q) at >=80%-conserved sites (%)")
ax[2].set_ylim(-5, 108)
ax[2].set_title("C. CAG meaning vs sequence length (T80)", fontweight="bold", fontsize=10)
h = [plt.Line2D([], [], marker="o", color=COL["clade"], ls="", label="clade: AP040136 genome"),
     plt.Line2D([], [], marker="D", mfc="white", mec=COL["clade"], ls="", label="clade: metagenome contig (not a genome)"),
     plt.Line2D([], [], marker="s", color=COL["endo"], ls="", label="endosymbiont genome <250 kb"),
     plt.Line2D([], [], marker="^", color=COL["arch"], ls="", label="archaeal control"),
     plt.Line2D([], [], marker="v", color=COL["bact"], ls="", label="bacterial control (labelled archaeal)")]
ax[2].legend(handles=h, frameon=False, fontsize=7.5, loc="center right")
ax[2].spines[["top", "right"]].set_visible(False)
plt.tight_layout()
plt.savefig(OUT / "Fig1_revised.png", dpi=200)
plt.savefig(OUT / "Fig1_revised.pdf")
print("saved", OUT / "Fig1_revised.png")
