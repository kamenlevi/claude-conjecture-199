#!/usr/bin/env python3
"""R3. Is each clade contig really part of the Sukunaarchaeum clade? Test WITHOUT using the CAG/CAA signal.

Concatenated ribosomal-protein phylogeny (LG+G4, IQ-TREE 3, UFBoot 1000, 1 thread):
  taxa   = AP040136 + the three ERZ contigs (CAG/CAA translated as X, so codon meaning plays no role)
           + the 9 archaeal control genomes (ORFs from the same extractor, standard translation)
           + 22 archaea with reviewed Swiss-Prot ribosomal proteins
  markers= every Swiss-Prot archaeal ribosomal-protein family (RS*/RL*) with >=40 reviewed archaeal entries
  per family: hmmbuild from the Swiss-Prot archaeal alignment -> hmmsearch (i-E <= 1e-5) over all ORFs of every genome ->
              best ORF per genome -> MAFFT -> drop columns with >50% gaps/X -> concatenate.
Outputs (audit/fix/results/r3/): marker table, supermatrix, tree, and r3_membership_summary.json
"""
import gzip
import io
import json
import re
import subprocess
import importlib.util
from collections import defaultdict
from pathlib import Path

import pandas as pd
from Bio import Phylo, SeqIO

B = Path(__file__).resolve().parents[3]
R = B / "audit/fix/results/r3"
R.mkdir(parents=True, exist_ok=True)
sp = importlib.util.spec_from_file_location("s02", B / "scripts/02_codon_meaning_and_controls.py")
s02 = importlib.util.module_from_spec(sp)
sp.loader.exec_module(s02)

ann = pd.read_csv(B / "audit/fix/tables/control_annotation.tsv", sep="\t")
arch_ctrl = list(ann[(ann.set != "ultra_reduced_ctrl") & (ann.domain == "Archaea")].genome)
clade = ["AP040136", "ERZ28654971", "ERZ21818090", "ERZ925373"]

# ---- reference families
txt = gzip.decompress((B / "data/sprot/sprot_archaea.fasta.gz").read_bytes()).decode()
fam = defaultdict(dict)
for r in SeqIO.parse(io.StringIO(txt), "fasta"):
    pre, org = r.id.split("|")[2].rsplit("_", 1)
    if re.match(r"^R[LS]\d+[A-Z]*$", pre):
        fam[pre].setdefault(org, str(r.seq))
fams = sorted([f for f, v in fam.items() if len(v) >= 40])
orgcount = defaultdict(int)
for f in fams:
    for o in fam[f]:
        orgcount[o] += 1
ref_orgs = [o for o, _ in sorted(orgcount.items(), key=lambda x: -x[1])[:22]]
print(f"{len(fams)} ribosomal-protein families; reference organisms: {ref_orgs}")

# ---- ORFs of every genome
allfaa = R / "all_orfs.faa"
orf_seq = {}
with open(allfaa, "w") as out:
    for g in clade + arch_ctrl:
        sub = "clade" if g in clade else "controls"
        for oid, nt, am, astd in s02.extract_orfs_from_fna(B / "data" / sub / f"{g}.fna", code4=False, min_aa=40):
            seq = am if g in clade else astd
            seq = seq.replace("*", "")
            orf_seq[f"{g}@@{oid}"] = seq
            out.write(f">{g}@@{oid}\n{seq}\n")

# ---- per family: HMM from references, search, collect best ORF per genome
hits = []
fam_seqs = {}
for f in fams:
    refs = {f"{o}": fam[f][o] for o in ref_orgs if o in fam[f]}
    fa = R / f"{f}_refs.faa"
    fa.write_text("".join(f">{o}\n{s}\n" for o, s in refs.items()))
    aln = subprocess.run(["nice", "-n", "15", "mafft", "--quiet", "--auto", str(fa)], capture_output=True, text=True, check=True).stdout
    (R / f"{f}_refs.aln.faa").write_text(aln)
    subprocess.run(["hmmbuild", "--amino", "-n", f, str(R / f"{f}.hmm"), str(R / f"{f}_refs.aln.faa")], check=True, capture_output=True)
    subprocess.run(["nice", "-n", "15", "hmmsearch", "--cpu", "1", "-E", "1e-3", "--domtblout", str(R / f"{f}.dom"), "-o", "/dev/null",
                    str(R / f"{f}.hmm"), str(allfaa)], check=True)
    best = {}
    for line in open(R / f"{f}.dom"):
        if line.startswith("#"):
            continue
        p = line.split()
        g = p[0].split("@@")[0]
        sc, ie = float(p[13]), float(p[12])
        if ie <= 1e-5 and (g not in best or sc > best[g][0]):
            best[g] = (sc, p[0], ie)
    fam_seqs[f] = dict(refs)
    for g, (sc, oid, ie) in best.items():
        fam_seqs[f][g] = orf_seq[oid]
        hits.append(dict(family=f, genome=g, orf=oid, score=sc, i_Evalue=ie))
hit = pd.DataFrame(hits)
hit.to_csv(R / "r3_marker_hits.tsv", sep="\t", index=False)
cnt = hit.groupby("genome").family.nunique().reindex(clade + arch_ctrl).fillna(0).astype(int)
print("markers found per genome:", cnt.to_dict())

# ---- align families with hits, trim, concatenate
taxa = ref_orgs + clade + arch_ctrl
blocks = {t: [] for t in taxa}
used = []
for f in fams:
    seqs = fam_seqs[f]
    if sum(1 for g in clade if g in seqs) == 0 and sum(1 for g in arch_ctrl if g in seqs) < 3:
        continue
    fa = R / f"{f}_all.faa"
    fa.write_text("".join(f">{t}\n{s}\n" for t, s in seqs.items()))
    aln = subprocess.run(["nice", "-n", "15", "mafft", "--quiet", "--auto", str(fa)], capture_output=True, text=True, check=True).stdout
    al = {r.id: str(r.seq) for r in SeqIO.parse(io.StringIO(aln), "fasta")}
    n = len(next(iter(al.values())))
    keep = [i for i in range(n) if sum(1 for s in al.values() if s[i] in "-X") / len(al) <= 0.5]
    if len(keep) < 30:
        continue
    used.append((f, len(keep)))
    for t in taxa:
        blocks[t].append("".join(al[t][i] for i in keep) if t in al else "-" * len(keep))
super_fa = R / "rp_supermatrix.faa"
ncols = sum(k for _, k in used)
with open(super_fa, "w") as out:
    for t in taxa:
        out.write(f">{t}\n{''.join(blocks[t])}\n")
print(f"supermatrix: {len(taxa)} taxa x {ncols} columns from {len(used)} families")
occ = {t: sum(1 for b in blocks[t] if set(b) - {"-", "X"}) for t in taxa}
nongap = {t: sum(1 for ch in "".join(blocks[t]) if ch not in "-X") for t in taxa}

subprocess.run(["nice", "-n", "15", "iqtree3", "-s", str(super_fa), "-m", "LG+G4", "-B", "1000", "-nt", "1", "-seed", "199", "-pre", str(R / "rp_tree"), "-redo", "--quiet"], check=True)
tree = Phylo.read(str(R / "rp_tree.treefile"), "newick")

# ---- split analysis (unrooted): is there an edge separating exactly the clade (or a subset) from everything else?
names = {t.name for t in tree.get_terminals()}
def tips(cl):
    return {t.name for t in cl.get_terminals()}
splits = []
for cl in tree.get_nonterminals():
    s = tips(cl)
    if 1 < len(s) < len(names) - 1:
        splits.append((s, cl.confidence))
def find_split(target):
    for s, conf in splits:
        if s == target or names - s == target:
            return conf
    return None
well = [c for c in clade if nongap[c] >= 100]
res = dict(n_taxa=len(taxa), n_columns=ncols, n_families_used=len(used), markers_found=cnt.to_dict(),
           nongap_residues_in_supermatrix={c: nongap[c] for c in clade}, families_with_data={c: occ[c] for c in clade},
           clade_taxa_in_tree=well, support_for_exact_clade_split={},
           )
for k in range(len(well), 1, -1):
    pass
res["support_all_clade_taxa_one_split"] = find_split(set(well))
for c in well:
    if c == "AP040136":
        continue
    res["support_split_AP040136_plus_" + c] = find_split({"AP040136", c})
# smallest clade (rooted on first reference) containing all clade taxa
tree.root_with_outgroup("SACS2")
mrca = tree.common_ancestor(well)
res["smallest_clade_containing_all_clade_taxa"] = dict(n_tips=len(tips(mrca)), tips=sorted(tips(mrca)), support=mrca.confidence,
                                                      non_clade_tips=sorted(tips(mrca) - set(well)))
for c in well:
    others = [x for x in well if x != c]
    m2 = tree.common_ancestor(others)
    res.setdefault("mrca_of_other_clade_taxa_excluding", {})[c] = dict(n_tips=len(tips(m2)), non_clade_tips=sorted(tips(m2) - set(others)), support=m2.confidence)
(R / "r3_membership_summary.json").write_text(json.dumps(res, indent=2, default=str))
print(json.dumps(res, indent=1, default=str))
Phylo.draw_ascii(tree, file=open(R / "rp_tree_ascii.txt", "w"))
