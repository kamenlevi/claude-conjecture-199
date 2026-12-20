#!/usr/bin/env python3
"""R0 (for F4). Domain / lineage of every control genome, read from the first FASTA header of the genome
file. The assignment is a manual curation from those header strings (stored in the output so it can be audited)."""
import pandas as pd
from pathlib import Path
B = Path(__file__).resolve().parents[3]
CUR = {  # genome -> (domain, lineage note), keyed on the header text shown in the output
    "GCA_000008085.1": ("Archaea", "Nanoarchaeota (DPANN)"),
    "GCA_000402355.1": ("Archaea", "Iainarchaeota (DPANN)"),
    "GCA_018829335.1": ("Archaea", "Micrarchaeota (DPANN)"),
    "GCA_027068385.1": ("Archaea", "Heimdallarchaeota (Asgard)"),
    "GCA_030055615.1": ("Archaea", "Methanothermobacter (Euryarchaeota)"),
    "GCA_035655375.1": ("Archaea", "unclassified archaeon MAG"),
    "GCF_000016525.1": ("Archaea", "Methanobrevibacter (Euryarchaeota)"),
    "GCF_000017185.1": ("Archaea", "Methanococcus (Euryarchaeota)"),
    "GCF_000091665.1": ("Archaea", "Methanocaldococcus (Euryarchaeota)"),
    "GCA_002399785.1": ("Bacteria", "Bacillales UBA MAG"),
    "GCA_002404835.1": ("Bacteria", "Bacillales UBA MAG"),
    "GCA_002438785.1": ("Bacteria", "Bacillales UBA MAG"),
    "GCA_002483745.1": ("Bacteria", "Bacillales UBA MAG"),
    "GCF_003550015.1": ("Bacteria", "Anaeroplasma (Mollicutes)"),
    "GCA_000023645.1": ("Bacteria", "Hodgkinia (endosymbiont)"), "GCA_000147015.1": ("Bacteria", "Zinderia (endosymbiont)"),
    "GCF_000010365.1": ("Bacteria", "Carsonella (endosymbiont)"), "GCF_000017525.1": ("Bacteria", "Sulcia (endosymbiont)"),
    "GCF_000219195.1": ("Bacteria", "Tremblaya (endosymbiont)"), "GCF_000442605.1": ("Bacteria", "Nasuia (endosymbiont)"),
}
gs = pd.read_csv(B / "audit/fix/results/r1_genome_stats.tsv", sep="\t").set_index("genome")
rows = []
for sub in ["controls", "ultra_reduced"]:
    for f in sorted((B / "data" / sub).glob("*.fna")):
        hdr = open(f).readline().strip()
        dom, lin = CUR[f.stem]
        rows.append(dict(genome=f.stem, set="archaeal_dpann_ctrl_as_labelled" if sub == "controls" else "ultra_reduced_ctrl",
                         domain=dom, lineage=lin, length_bp=int(gs.loc[f.stem, "length_bp"]), gc=gs.loc[f.stem, "gc"],
                         gc3=gs.loc[f.stem, "gc3"], genetic_code_used=int(gs.loc[f.stem, "code"]), first_fasta_header=hdr[:120]))
df = pd.DataFrame(rows)
(B / "audit/fix/tables").mkdir(exist_ok=True, parents=True)
df.to_csv(B / "audit/fix/tables/control_annotation.tsv", sep="\t", index=False)
print(df.drop(columns=["first_fasta_header"]).to_string(index=False))
print(df[df.set == "archaeal_dpann_ctrl_as_labelled"].domain.value_counts().to_dict())
