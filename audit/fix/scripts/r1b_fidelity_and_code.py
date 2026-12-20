#!/usr/bin/env python3
"""R1b. (1) Fidelity: columns of the R1 rerun vs the original results/02 table, per genome.
(2) Genetic-code assignment table with evidence (GFF transl_table, TGA diagnostic).
(3) Effect of the code-4 fix on the endosymbiont pool (original vs corrected)."""
import numpy as np, pandas as pd, re
from pathlib import Path
B = Path(__file__).resolve().parents[3]; R = B/"audit/fix/results"
o = pd.read_csv(B/"results/02_codon_meaning_all_genomes.tsv", sep="\t").set_index("genome")
n = pd.read_csv(R/"r1_codon_meaning_all_genomes.tsv", sep="\t").set_index("genome")
rows = []
for g in n.index:
    cols = [c for c in n.columns if c != "group"]
    diff = [c for c in cols if not (pd.isna(o.loc[g, c]) and pd.isna(n.loc[g, c])) and
            not np.isclose(float(o.loc[g, c]), float(n.loc[g, c]), rtol=1e-9, equal_nan=True)]
    rows.append(dict(genome=g, group=n.loc[g, "group"], n_columns_compared=len(cols), n_columns_differing=len(diff),
                     differing=",".join(diff[:6]) + ("..." if len(diff) > 6 else "")))
fid = pd.DataFrame(rows); fid.to_csv(R/"r1_fidelity_vs_original.tsv", sep="\t", index=False)

gs = pd.read_csv(R/"r1_genome_stats.tsv", sep="\t").set_index("genome")
tga = pd.read_csv(R/"r1_tga_diagnostic.tsv", sep="\t")
names = {"GCA_000023645.1": "Candidatus Hodgkinia cicadicola", "GCA_000147015.1": "Candidatus Zinderia insecticola",
         "GCF_000010365.1": "Candidatus Carsonella ruddii", "GCF_000017525.1": "Candidatus Sulcia muelleri",
         "GCF_000219195.1": "Candidatus Tremblaya princeps", "GCF_000442605.1": "Candidatus Nasuia deltocephalinicola"}
code = []
for g, nm in names.items():
    gff = B/"data/ultra_reduced"/f"{g}.gff"
    if gff.exists():
        tt = [m for m in re.findall(r"transl_table=(\d+)", gff.read_text())]
        gffev = f"NCBI GFF transl_table={'/'.join(sorted(set(tt)))} on {len(tt)} CDS"
    else:
        gffev = "no GFF downloaded"
    t4 = tga[(tga.genome == g) & (tga.code_run == 4)].iloc[0]
    t11 = tga[(tga.genome == g) & (tga.code_run == 11)].iloc[0]
    code.append(dict(genome=g, organism=nm, code_used_in_original=4 if g == "GCA_000023645.1" else 11,
                     code_used_in_rerun=int(gs.loc[g, "code"]), gff_evidence=gffev,
                     tga_sites_code4_run=int(t4.n_tga_sites_ge3hom), tga_sites_homolog_top_is_W=int(t4.n_top_W),
                     tga_top_aa_counts=t4.top_aa_counts))
cdf = pd.DataFrame(code); cdf.to_csv(R/"r1_genetic_code_assignment.tsv", sep="\t", index=False)
print(fid.to_string(index=False)); print(); print(cdf.to_string(index=False)); print(); print(tga.to_string(index=False))
# effect on pooled endosymbiont counts
for t in ["T80", "T100"]:
    for label, df in [("original", o), ("rerun", n)]:
        u = df[df.group == "ultra_reduced_ctrl"]
        print(t, label, "pooled ultra-reduced CAG E/Q =", int(u[f"{t}_CAG_E"].sum()), "/", int(u[f"{t}_CAG_Q"].sum()),
              "| CAA E/Q =", int(u[f"{t}_CAA_E"].sum()), "/", int(u[f"{t}_CAA_Q"].sum()))
