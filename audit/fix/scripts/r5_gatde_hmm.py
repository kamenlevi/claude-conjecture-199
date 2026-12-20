#!/usr/bin/env python3
"""R5 (+F10). Domain search for GatD / GatE with Pfam HMMs, plus a family-specific profile built from archaeal references.

Pfam HMMs (fetched one by one from InterPro, KB each; audit/downloads/pfam/):
  GatE (METTH O26803): PF02934 GatB_N, PF02938 GAD, PF02637 GatB_Yqey
  GatD (METTH O26802): PF18195 GatD_N, PF00710 Asparaginase, PF17763 Asparaginase_C
(The families come from the InterPro matches of the two Methanothermobacter reference proteins.)
Queries: the clade GatD/GatE sequences used by scripts/04 (results/trna_gatde/*_for_aln.faa, CLADE_* entries) and, as
positive controls, the archaeal Swiss-Prot references in the same files.
hmmscan is run with a liberal reporting threshold; each domain hit is then marked as passing or failing that family's own
GA (gathering) cut-off, so the report can say which domains are above the Pfam threshold, which are only suggestive, and
which are not detected.
Also: (i) a profile HMM built from the archaeal reference alignment only (clade sequences excluded) searched against the
clade sequences, and (ii) the residues at the GatD active-site positions in METTH numbering (corrects 'Lys252', a Val).
"""
import gzip
import re
import subprocess
from pathlib import Path

import pandas as pd
from Bio import SeqIO

B = Path(__file__).resolve().parents[3]
D = B / "audit/downloads/pfam"
R = B / "audit/fix/results/r5"
R.mkdir(parents=True, exist_ok=True)
FAM = {"PF02934": "GatB_N", "PF02938": "GAD", "PF02637": "GatB_Yqey", "PF18195": "GatD_N", "PF00710": "Asparaginase", "PF17763": "Asparaginase_C"}

# --- build pressed HMM database
db = R / "gatde_pfam.hmm"
with open(db, "wb") as out:
    for pf in FAM:
        out.write(gzip.decompress((D / f"{pf}.hmm.gz").read_bytes()))
subprocess.run(["hmmpress", "-f", str(db)], check=True, capture_output=True)
ga = {}
for blk in db.read_text().split("//"):
    m = re.search(r"^ACC\s+(\S+)", blk, re.M)
    g = re.search(r"^GA\s+(\S+)\s+(\S+);", blk, re.M)
    L = re.search(r"^LENG\s+(\d+)", blk, re.M)
    if m:
        ga[m.group(1).split(".")[0]] = (float(g.group(1)), float(g.group(2)), int(L.group(1)))

# --- queries
def read_fa(p):
    return {r.id: str(r.seq).replace("-", "").replace("*", "") for r in SeqIO.parse(p, "fasta")}
q = {}
for k in ["GATD", "GATE"]:
    for rid, s in read_fa(B / f"results/trna_gatde/{k}_for_aln.faa").items():
        q[rid] = (k, "clade" if rid.startswith("CLADE_") else "archaeal_reference", s)
with open(R / "queries.faa", "w") as f:
    for rid, (_, _, s) in q.items():
        f.write(f">{rid}\n{s}\n")
subprocess.run(["hmmscan", "--cpu", "2", "-E", "10", "--domE", "10", "--domtblout", str(R / "pfam_domtbl.txt"), "-o", "/dev/null",
                str(db), str(R / "queries.faa")], check=True)
rows = []
for line in open(R / "pfam_domtbl.txt"):
    if line.startswith("#"):
        continue
    p = line.split()
    acc = p[1].split(".")[0]
    rid = p[3]
    rows.append(dict(query=rid, kind=q[rid][1], gene=q[rid][0], qlen=int(p[5]), family=FAM[acc], pfam=acc, hmm_len=int(p[2]),
                     seq_Evalue=float(p[6]), dom_score=float(p[13]), dom_cEvalue=float(p[11]), dom_iEvalue=float(p[12]),
                     hmm_from=int(p[15]), hmm_to=int(p[16]), env_from=int(p[19]), env_to=int(p[20]),
                     GA_domain_cutoff=ga[acc][1], passes_GA=float(p[13]) >= ga[acc][1],
                     hmm_coverage=round((int(p[16]) - int(p[15]) + 1) / ga[acc][2], 2)))
df = pd.DataFrame(rows)
df.to_csv(R / "r5_pfam_domain_hits.tsv", sep="\t", index=False)

# --- summary per query x family: best domain
best = df.sort_values("dom_score", ascending=False).groupby(["query", "family"], as_index=False).first()
best = best[["query", "kind", "gene", "qlen", "family", "dom_score", "GA_domain_cutoff", "passes_GA", "dom_iEvalue", "hmm_coverage", "env_from", "env_to"]]
expected = {"GATE": ["GatB_N", "GAD", "GatB_Yqey"], "GATD": ["GatD_N", "Asparaginase", "Asparaginase_C"]}
full = []
for rid, (g, kind, s) in q.items():
    for fam in expected[g]:
        r = best[(best["query"] == rid) & (best.family == fam)]
        if len(r):
            full.append(r.iloc[0].to_dict())
        else:
            full.append(dict(query=rid, kind=kind, gene=g, qlen=len(s), family=fam, dom_score=float("nan"), GA_domain_cutoff=ga[[k for k, v in FAM.items() if v == fam][0]][1],
                             passes_GA=False, dom_iEvalue=float("nan"), hmm_coverage=0.0, env_from=0, env_to=0))
full = pd.DataFrame(full)
full.to_csv(R / "r5_pfam_summary_by_query.tsv", sep="\t", index=False)
cl = full[full.kind == "clade"]
ref = full[full.kind == "archaeal_reference"]
print("== clade sequences x expected Pfam domains (best domain hit)")
print(cl.to_string(index=False, float_format=lambda x: f"{x:.3g}"))
print("== archaeal references: share passing GA per family")
print(ref.groupby(["gene", "family"]).passes_GA.agg(["sum", "count"]).to_string())

# --- profile HMM from archaeal references only, searched against clade sequences
prof_rows = []
for k in ["GATD", "GATE"]:
    refs = {rid: s for rid, (g, kd, s) in q.items() if g == k and kd == "archaeal_reference"}
    (R / f"{k}_refs.faa").write_text("".join(f">{i}\n{s}\n" for i, s in refs.items()))
    aln = subprocess.run(["mafft", "--quiet", "--localpair", "--maxiterate", "1000", str(R / f"{k}_refs.faa")], capture_output=True, text=True, check=True).stdout
    (R / f"{k}_refs.aln.faa").write_text(aln)
    subprocess.run(["hmmbuild", "--amino", "-n", f"{k}_archaeal_refs", str(R / f"{k}_refs.hmm"), str(R / f"{k}_refs.aln.faa")], check=True, capture_output=True)
    cq = {rid: s for rid, (g, kd, s) in q.items() if g == k and kd == "clade"}
    (R / f"{k}_clade.faa").write_text("".join(f">{i}\n{s}\n" for i, s in cq.items()))
    subprocess.run(["hmmsearch", "--cpu", "2", "-E", "10", "--domE", "10", "--domtblout", str(R / f"{k}_prof_domtbl.txt"), "-o", "/dev/null",
                    str(R / f"{k}_refs.hmm"), str(R / f"{k}_clade.faa")], check=True)
    for line in open(R / f"{k}_prof_domtbl.txt"):
        if line.startswith("#"):
            continue
        p = line.split()
        prof_rows.append(dict(gene=k, query=p[0], qlen=int(p[2]), n_ref_seqs=len(refs), full_seq_Evalue=float(p[6]), dom_score=float(p[13]),
                              dom_iEvalue=float(p[12]), model_from=int(p[15]), model_to=int(p[16]), model_len=int(p[5]), env_from=int(p[19]), env_to=int(p[20])))
pd.DataFrame(prof_rows).to_csv(R / "r5_profile_search.tsv", sep="\t", index=False)
print("== archaeal-reference profile vs clade sequences")
print(pd.DataFrame(prof_rows).to_string(index=False, float_format=lambda x: f"{x:.3g}"))

# --- GatD active-site residues in METTH numbering (from the existing alignment)
aln = {r.id: str(r.seq) for r in SeqIO.parse(B / "results/trna_gatde/GATD_aligned.faa", "fasta")}
refid = next(k for k in aln if "GATD_METTH" in k)
sid = "CLADE_AP040136_GATD"
refs_other = [k for k in aln if not k.startswith("CLADE_")]
r2c, pos = {}, 0
for col, ch in enumerate(aln[refid]):
    if ch != "-":
        pos += 1
        r2c[pos] = col
rows = []
for pos_ in [100, 101, 102, 176, 177, 178, 179, 252]:
    col = r2c[pos_]
    colres = [aln[k][col] for k in refs_other]
    rows.append(dict(METTH_pos=pos_, METTH_residue=aln[refid][col], AP040136_residue=aln[sid][col],
                     fraction_of_archaeal_refs_with_METTH_residue=round(sum(c == aln[refid][col] for c in colres) / len(colres), 2)))
def window(a, c0, c1):
    return a[c0:c1 + 1]
pd.DataFrame(rows).to_csv(R / "r5_gatd_active_site.tsv", sep="\t", index=False)
print(pd.DataFrame(rows).to_string(index=False))
for pos_ in (101, 177):
    c = r2c[pos_]
    print(f"motif around METTH {pos_}: METTH={window(aln[refid], c-4, c+6)} AP040136={window(aln['CLADE_AP040136_GATD'], c-4, c+6)}")
