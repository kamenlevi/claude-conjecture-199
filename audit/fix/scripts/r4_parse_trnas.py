#!/usr/bin/env python3
"""R4. Rebuild Table S2 from tRNAscan-SE 2.0.12 (Infernal 1.1.5) output.

Replaces the custom cloverleaf parser of scripts/04. All 24 genomes were scanned (clade contigs with --max -X 10; the
others in default mode; archaea/clade with -A, bacteria with -B). Every tRNA whose anticodon is CUG/UUG (Gln) or CUC/UUC
(Glu) is kept, whatever isotype the covariance model prefers; the model's own isotype call and flags (pseudo, IPD) are
recorded. Sprinzl positions are counted from the Infernal structure: position 1 is the first base, position 72 is the last paired
base ('<') of the acceptor stem, pos 63 = pos72-9, pos 51 = pos72-21, T54-C56 = pos72-18..-16 (canonical 5-bp T-stem + 7-nt
T-loop; the base counting is exact for those lengths). Checked by: 5' strand '>>>>>>>', 3' acceptor run >=7, no truncation or
intron (register_ok), and T54-T55-C56 = UUC (Tloop_is_UUC).
A pair is Watson-Crick if A:U, U:A, G:C, C:G; G:U/U:G wobble; else mismatch.
Also compares the controls with the NCBI GFF tRNA annotation where one exists (recall of the scan).
"""
import re
from pathlib import Path

import pandas as pd

B = Path(__file__).resolve().parents[3]
T = B / "audit/fix/results/trnascan"
ann = pd.read_csv(B / "audit/fix/tables/control_annotation.tsv", sep="\t").set_index("genome")
GLN = {"CUG": "Gln", "UUG": "Gln"}
GLU = {"CUC": "Glu", "UUC": "Glu"}
WC = {("A", "U"), ("U", "A"), ("G", "C"), ("C", "G")}
WOB = {("G", "U"), ("U", "G")}
pt = lambda a, b: "WC" if (a, b) in WC else ("wobble" if (a, b) in WOB else "mismatch")


def parse_ss(path):
    recs, cur = {}, None
    for line in open(path):
        line = line.rstrip("\n")
        m = re.match(r"(\S+)\.trna(\d+) \((\d+)-(\d+)\)\s+Length: (\d+) bp", line)
        if m:
            cur = (m.group(1), int(m.group(2)))
            recs[cur] = dict(length=int(m.group(5)))
        elif cur and line.startswith("Seq: "):
            recs[cur]["seq"] = line[5:]
        elif cur and line.startswith("Str: "):
            recs[cur]["str"] = line[5:]
    return recs


rows = []
sources = [("AP040136", "clade", "AP040136_max"), ("ERZ28654971", "clade", "ERZ28654971"), ("ERZ21818090", "clade", "ERZ21818090"),
           ("ERZ925373", "clade", "ERZ925373")]
for g in ann.index:
    sources.append((g, "ultra_reduced_ctrl" if ann.loc[g, "set"] == "ultra_reduced_ctrl" else "archaeal_dpann_ctrl_as_labelled", g))
n_total = {}
for genome, group, stem in sources:
    out, ss = T / f"{stem}.out", T / f"{stem}.ss"
    if not out.exists():
        print("MISSING", stem)
        continue
    sst = parse_ss(ss)
    n_total[genome] = 0
    for line in open(out):
        p = line.rstrip("\n").split("\t")
        if len(p) < 11 or not p[1].strip().isdigit():
            continue
        n_total[genome] += 1
        contig, num = p[0].strip(), int(p[1])
        b, e = int(p[2]), int(p[3])
        ttype, ac = p[4].strip(), p[5].strip().replace("T", "U")
        if ac not in GLN and ac not in GLU:
            continue
        r = sst[(contig, num)]
        seq = r["seq"].upper().replace("U", "T")
        st = r["str"]
        L = len(seq)
        note = p[11].strip() if len(p) > 11 else ""
        intron = int(p[6]) > 0
        # Sprinzl numbering from the Infernal structure: position 1 = first base (paired with the LAST '<' = position 72),
        # position 73 = the base after it. Position p (>=49) is then at index idx72 - (72 - p).
        idx72 = max(i for i, ch in enumerate(st) if ch == "<")
        run = 0
        while idx72 - run >= 0 and st[idx72 - run] == "<":
            run += 1
        trunc = "trunc" in note
        ok_reg = st[:7] == ">>>>>>>" and run >= 7 and idx72 >= 40 and not trunc and not intron
        s = seq.replace("T", "U")
        p1, p72 = s[0], s[idx72]
        p51, p63 = s[idx72 - 21], s[idx72 - 9]
        p73 = s[idx72 + 1] if idx72 + 1 < L else "-"
        rows.append(dict(
            genome=genome, group=group, domain=ann.loc[genome, "domain"] if genome in ann.index else "Archaea (clade)",
            contig=contig, start=min(b, e), end=max(b, e), strand="+" if b < e else "-",
            isotype_by_anticodon=GLN.get(ac) or GLU.get(ac), anticodon=ac, trnascan_type=ttype, inf_score=float(p[8]),
            isotype_CM=p[9].strip(), isotype_CM_score=float(p[10]), note=note, pseudo_flag="pseudo" in note,
            isotype_mismatch_flag="IPD" in note or p[9].strip() != ttype, truncated_flag="trunc" in note, has_intron=intron,
            length=L, seq_as_called=s, structure=st, register_ok=ok_reg,
            p1_72=f"{p1}:{p72}", p1_72_type=pt(p1, p72), p2_71=f"{s[1]}:{s[idx72-1]}", p3_70=f"{s[2]}:{s[idx72-2]}", p73=p73,
            p51_63=f"{p51}:{p63}", p51_63_type=pt(p51, p63), Tloop_54_56=s[idx72 - 18:idx72 - 15], Tloop_is_UUC=s[idx72 - 18:idx72 - 15] == "UUC"))
df = pd.DataFrame(rows)
df.to_csv(B / "audit/fix/tables/TableS2_trna_gln_glu_tRNAscanSE.tsv", sep="\t", index=False)

# --- summaries
print("tRNA genes called per genome (all isotypes):", n_total)
cols = ["genome", "group", "contig", "start", "end", "strand", "anticodon", "trnascan_type", "isotype_CM", "inf_score", "note", "length", "register_ok", "p1_72", "p1_72_type", "p51_63", "p51_63_type", "Tloop_is_UUC"]
pd.set_option("display.width", 250)
print(df[cols].to_string(index=False))

# --- recall vs NCBI GFF for controls, and vs the GenBank record for AP040136
rec = []
for g in ann.index:
    gff = B / "data" / ("ultra_reduced" if ann.loc[g, "set"] == "ultra_reduced_ctrl" else "controls") / f"{g}.gff"
    if not gff.exists():
        rec.append(dict(genome=g, gff="none")); continue
    ann_ = []
    for line in open(gff):
        if line.startswith("#"):
            continue
        q = line.rstrip("\n").split("\t")
        if len(q) >= 9 and q[2] == "tRNA" and re.search(r"tRNA-(Gln|Glu)", q[8]):
            ann_.append((q[0], int(q[3]), int(q[4]), re.search(r"tRNA-(Gln|Glu)", q[8]).group(1)))
    sub = df[df.genome == g]
    hit = 0
    for c, s0, e0, iso in ann_:
        if ((sub.contig == c) & (sub.start <= e0) & (sub.end >= s0)).any():
            hit += 1
    rec.append(dict(genome=g, gff="yes", gff_gln_glu_trnas=len(ann_), recovered_by_trnascan=hit, trnascan_gln_glu_total=len(sub)))
rec = pd.DataFrame(rec)
rec.to_csv(B / "audit/fix/results/r4_gff_recall.tsv", sep="\t", index=False)
print(rec.to_string(index=False))
