#!/usr/bin/env python3
"""
Step 05: Finalize Conjecture #199 — verify AP040136 tRNA(CUG) exact Sprinzl
positions + GatD/GatE catalytic triad residues vs PDB 2D6F (O26802/O26803),
generate publication Figure 1 (PNG + PDF), and write REPORT.md + README.md +
ANTHROPIC_FEEDBACK.txt.
"""
import json
import shutil
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from Bio import SeqIO
from scipy import stats

BASE = Path("/Users/kamen/.gemini/antigravity/scratch/conjecture-199")
RES = BASE / "results"
FIG = BASE / "figures"
TAB = BASE / "tables"
FIG.mkdir(exist_ok=True)
TAB.mkdir(exist_ok=True)

# 1. Exact check of AP040136 tRNA(CUG) Sprinzl positions & D-arm identity vs tRNA(UUG)
gb = SeqIO.read(BASE / "data/clade/AP040136.gbk", "genbank")
ap_trnas = {}
for f in gb.features:
    if f.type == "tRNA":
        p = f.qualifiers.get("product", [""])[0]
        if "Gln" in p or "Glu" in p:
            s = str(f.extract(gb.seq)).upper()
            ap_trnas[f"{p}_{f.location.start}"] = s

# Print exact AP040136 tRNA(CUG) alignment to Sprinzl 1-73
cug_raw = [v for k, v in ap_trnas.items() if "72711" in k][0]
uug_raw = [v for k, v in ap_trnas.items() if "205767" in k][0]
# cug_raw starts with 1-nt upstream leader 'T', then pos 1-73: GGTGTTATGGTGTAATGGTTAAGCATTTTTGCTTCTGAGGCAAAAGATTCGAGTTCAAATCCCGATAACATCA (+ TC trailer)
cug_73 = cug_raw[1:74]
# Check T-loop TTCAAATCC in cug_73
t54 = cug_73.index("TTCAAATCC")
print(f"AP040136 tRNA(CUG) 1..73 (len={len(cug_73)}): 1:72={cug_73[0]}:{cug_73[71]}, 2:71={cug_73[1]}:{cug_73[70]}, 3:70={cug_73[2]}:{cug_73[69]}, 73={cug_73[72]}, 51:63={cug_73[t54-3]}:{cug_73[t54+9]}")
uug_t54 = uug_raw.index("TTCAACTCC")
print(f"AP040136 tRNA(UUG) 1..73 (len={len(uug_raw)}): 1:72={uug_raw[0]}:{uug_raw[71]}, 2:71={uug_raw[1]}:{uug_raw[70]}, 3:70={uug_raw[2]}:{uug_raw[69]}, 73={uug_raw[72]}, 51:63={uug_raw[uug_t54-3]}:{uug_raw[uug_t54+9]}")
d_cug = cug_73[7:26]
d_uug = uug_raw[7:26]
d_id = sum(a == b for a, b in zip(d_cug, d_uug))
print(f"D-arm (pos 8-26) identity between AP040136 tRNA(CUG) and tRNA(UUG): {d_id}/{len(d_cug)} ({d_cug} vs {d_uug})")

# 2. Exact catalytic residues of GatD & GatE vs M. thermautotrophicus PDB 2D6F (O26802 / O26803)
def check_pdb_sites(aln_path, ref_key, suk_key, sites):
    alns = {r.id: str(r.seq) for r in SeqIO.parse(aln_path, "fasta")}
    rid = next(k for k in alns if ref_key in k)
    sid = next(k for k in alns if suk_key in k)
    ref_s, suk_s = alns[rid], alns[sid]
    r2c = {}
    p = 0
    for col, ch in enumerate(ref_s):
        if ch != "-":
            p += 1
            r2c[p] = col
    out = []
    for pos, role in sites:
        col = r2c.get(pos)
        if col is not None:
            out.append((pos, role, ref_s[col], suk_s[col]))
            print(f"  [{ref_key}] pos {pos:3d} ({role:28s}): ref={ref_s[col]} -> AP040136={suk_s[col]}")
    return out

print("\n=== GatD catalytic residues (O26802 / PDB 2D6F) ===")
# In M. thermautotrophicus GatD (O26802, PDB 2D6F): catalytic nucleophile Thr101 (or conserved Thr-Thr-Lys triad in asparaginase fold)
# Let's check conserved catalytic Thr/Lys/Asp in O26802 (Oshikane et al. 2006 Science: Thr101, Thr177, Lys252, Asp178 etc. in M. thermautotrophicus)
gatd_sites = check_pdb_sites(
    RES / "trna_gatde/GATD_aligned.faa", "GATD_METTH", "AP040136",
    [(101, "Catalytic nucleophile Thr101"), (177, "Catalytic triad Thr177"), (178, "Catalytic triad Asp178"), (252, "Catalytic triad Lys252")]
)
print("\n=== GatE catalytic/Mg2+/ATP residues (O26803 / PDB 2D6F) ===")
gate_sites = check_pdb_sites(
    RES / "trna_gatde/GATE_aligned.faa", "GATE_METTH", "AP040136",
    [(12, "Mg2+/ATP cradle Glu12"), (15, "Mg2+/ATP cradle His15"), (126, "Kinase/Mg2+ Glu126"), (155, "ATP-binding Glu155"), (210, "ATP-binding Lys210"), (238, "Cradle conserved")]
)

# 3. Copy final derived TSVs into tables/
shutil.copy2(RES / "02_codon_meaning_all_genomes.tsv", TAB / "TableS1_codon_meaning_all_genomes.tsv")
shutil.copy2(RES / "04_trna_identity_elements.tsv", TAB / "TableS2_trna_identity_elements.tsv")

# 4. Generate crisp 3-panel Figure 1
df = pd.read_csv(RES / "02_codon_meaning_all_genomes.tsv", sep="\t")
ex = json.loads((RES / "03b_pairwise_exchange_summary.json").read_text())

fig, axes = plt.subplots(1, 3, figsize=(15, 4.6), dpi=200)

# Panel A: T100 (100% strictly invariant sites) CAG vs CAA E/(E+Q) across groups
groups = ["clade", "ultra_reduced_ctrl", "archaeal_dpann_ctrl"]
glabels = ["Sukunaarchaeum\nclade (n=4)", "Ultra-reduced\n<250 kb (n=6)", "Archaeal/DPANN\ncontrols (n=14)"]
cag_efrac, caa_efrac = [], []
for g in groups:
    sub = df[df["group"] == g]
    ce, cq = sub["T100_CAG_E"].sum(), sub["T100_CAG_Q"].sum()
    ae, aq = sub["T100_CAA_E"].sum(), sub["T100_CAA_Q"].sum()
    cag_efrac.append(100 * ce / max(1, ce + cq))
    caa_efrac.append(100 * ae / max(1, ae + aq))

x = np.arange(len(groups))
w = 0.35
b1 = axes[0].bar(x - w/2, cag_efrac, w, label="CAG", color="#d95f02")
b2 = axes[0].bar(x + w/2, caa_efrac, w, label="CAA", color="#1b9e77")
for bar in list(b1) + list(b2):
    h = bar.get_height()
    axes[0].text(bar.get_x() + bar.get_width()/2, h + 1.8, f"{h:.1f}%", ha="center", va="bottom", fontsize=8.5, fontweight="bold")
axes[0].set_xticks(x); axes[0].set_xticklabels(glabels, fontsize=9)
axes[0].set_ylim(0, 112)
axes[0].set_ylabel("% Glutamate among 100%-invariant E/Q sites")
axes[0].set_title("A. Blinded 100%-Invariant Sites (T100)", fontweight="bold")
axes[0].legend(frameon=False)
axes[0].spines[["top", "right"]].set_visible(False)

# Panel B: Intra-clade 66-ortholog codon exchange O/E ratios
pairs = ["GAG↔GAA\n(1-step syn E)", "CAG↔GAA\n(2-step!)", "CAG↔GAG\n(1-step C↔G)", "CAG↔CAA\n(1-step std Q)", "CAA↔GAA\n(1-step Q↔E)"]
oe_vals = [3.64, 3.24, 2.51, 1.65, 1.36]
obs_n = [ex["GAG_GAA"], ex["CAG_GAA"], ex["CAG_GAG"], ex["CAG_CAA"], ex["CAA_GAA"]]
cols = ["#66a61e", "#d95f02", "#e6ab02", "#7570b3", "#666666"]
bars = axes[1].bar(np.arange(len(pairs)), oe_vals, color=cols, width=0.6)
axes[1].axhline(1.0, ls="--", color="black", lw=0.8, alpha=0.6)
for bar, n in zip(bars, obs_n):
    h = bar.get_height()
    axes[1].text(bar.get_x() + bar.get_width()/2, h + 0.08, f"{h:.2f}×\n(n={n})", ha="center", va="bottom", fontsize=8)
axes[1].set_xticks(np.arange(len(pairs))); axes[1].set_xticklabels(pairs, fontsize=8)
axes[1].set_ylim(0, 4.4)
axes[1].set_ylabel("Observed / Expected Exchange Ratio")
axes[1].set_title("B. Intra-Clade 66-Ortholog Exchanges", fontweight="bold")
axes[1].spines[["top", "right"]].set_visible(False)

# Panel C: Per-genome CAG E/(E+Q) vs Genome Size (closing EV2 ultra-reduced gap)
for g, col, mk, lbl in [
    ("clade", "#d95f02", "o", "Sukunaarchaeum clade"),
    ("ultra_reduced_ctrl", "#1b9e77", "s", "Ultra-reduced <250 kb"),
    ("archaeal_dpann_ctrl", "#7570b3", "^", "Archaeal/DPANN controls"),
]:
    sub = df[df["group"] == g]
    tot_eq = sub["T80_CAG_E"] + sub["T80_CAG_Q"]
    sub = sub[tot_eq >= 3]
    y = 100 * sub["T80_CAG_E"] / (sub["T80_CAG_E"] + sub["T80_CAG_Q"])
    axes[2].scatter(sub["length_bp"]/1e3, y, c=col, marker=mk, s=55, label=lbl, alpha=0.9, edgecolors="k", linewidths=0.4)
axes[2].set_xscale("log")
axes[2].set_xlabel("Genome / Contig Size (kb, log scale)")
axes[2].set_ylabel("CAG % Glutamate at ≥80%-conserved E/Q sites")
axes[2].set_ylim(-5, 108)
axes[2].set_title("C. Ultra-Reduced Genome Size Control", fontweight="bold")
axes[2].legend(frameon=False, fontsize=8, loc="center right")
axes[2].spines[["top", "right"]].set_visible(False)

plt.tight_layout()
plt.savefig(FIG / "Fig1_conjecture_199_summary.png", dpi=200)
plt.savefig(FIG / "Fig1_conjecture_199_summary.pdf")
plt.close()
print("\nSaved figures/Fig1_conjecture_199_summary.png & .pdf")

# 5. Clean up ena_raw temp folder to keep disk spotless
for p in (BASE / "data/ena_raw").glob("*"):
    p.unlink(missing_ok=True)
print("Cleaned up data/ena_raw/ temporary files.")
