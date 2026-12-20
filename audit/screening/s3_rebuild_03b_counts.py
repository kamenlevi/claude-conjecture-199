#!/usr/bin/env python3
"""Try to rebuild results/03b_pairwise_exchange_summary.json from the saved ortholog
alignments (results/ortholog_alns/og_*.aln.faa) using the pair-counting loop that
scripts/03 runs but never saves (pair_exchanges). ORFs are re-extracted with a verbatim
copy of scripts/03 extract_orfs(); each aligned sequence is matched back to its ORF by
its masked amino-acid string."""
import json, sys
from collections import Counter
from pathlib import Path
from Bio import SeqIO
from Bio.Seq import Seq
B = Path("/Users/kamen/.gemini/antigravity/scratch/conjecture-199")
T = {"TTT":"F","TTC":"F","TTA":"L","TTG":"L","TCT":"S","TCC":"S","TCA":"S","TCG":"S","TAT":"Y","TAC":"Y","TAA":"*","TAG":"*","TGT":"C","TGC":"C","TGA":"*","TGG":"W","CTT":"L","CTC":"L","CTA":"L","CTG":"L","CCT":"P","CCC":"P","CCA":"P","CCG":"P","CAT":"H","CAC":"H","CAA":"Q","CAG":"Q","CGT":"R","CGC":"R","CGA":"R","CGG":"R","ATT":"I","ATC":"I","ATA":"I","ATG":"M","ACT":"T","ACC":"T","ACA":"T","ACG":"T","AAT":"N","AAC":"N","AAA":"K","AAG":"K","AGT":"S","AGC":"S","AGA":"R","AGG":"R","GTT":"V","GTC":"V","GTA":"V","GTG":"V","GCT":"A","GCC":"A","GCA":"A","GCG":"A","GAT":"D","GAC":"D","GAA":"E","GAG":"E","GGT":"G","GGC":"G","GGA":"G","GGG":"G"}
STARTS = {"ATG","GTG","TTG"}; MASK = {"CAG","CAA","GAG","GAA"}
def extract_orfs(fna_path, min_aa=60):
    orfs = {}
    for rec in SeqIO.parse(fna_path, "fasta"):
        seq_str = str(rec.seq).upper(); n = len(seq_str); cands = []
        for strand, s in [(1, seq_str), (-1, str(Seq(seq_str).reverse_complement()))]:
            for frame in range(3):
                pos = frame; in_s = None
                while pos + 3 <= n:
                    cod = s[pos:pos+3]; aa = T.get(cod, "X")
                    if aa == "*":
                        if in_s is not None and (pos - in_s)//3 >= min_aa:
                            gs = in_s if strand == 1 else n - pos; ge = pos if strand == 1 else n - in_s
                            cands.append(((pos - in_s)//3, gs, ge, strand, s[in_s:pos]))
                        in_s = None
                    else:
                        if in_s is None and cod in STARTS: in_s = pos
                    pos += 3
                if in_s is not None and (pos - in_s)//3 >= min_aa:
                    gs = in_s if strand == 1 else n - pos; ge = pos if strand == 1 else n - in_s
                    cands.append(((pos - in_s)//3, gs, ge, strand, s[in_s:pos]))
        cands.sort(key=lambda x: x[0], reverse=True); chosen = []
        for aa_len, gs, ge, st, nt in cands:
            if any(min(ge, cge) - max(gs, cgs) > 60 for _, cgs, cge, _, _ in chosen): continue
            chosen.append((aa_len, gs, ge, st, nt))
        for idx, (aa_len, gs, ge, st, nt) in enumerate(chosen):
            cods = [nt[i:i+3] for i in range(0, len(nt)-2, 3)]
            orfs[f"{fna_path.stem}|{rec.id}|{idx}"] = (nt, "".join("X" if c in MASK else T.get(c, "X") for c in cods))
    return orfs
by_mask = {}
for f in sorted((B/"data/clade").glob("*.fna")):
    for oid, (nt, am) in extract_orfs(f).items():
        by_mask[(f.stem, am)] = nt
pair_ex = Counter(); pair_same = Counter(); n_og = 0; missing = 0; per_og = []
for aln in sorted((B/"results/ortholog_alns").glob("og_*.aln.faa")):
    al = {r.id: str(r.seq) for r in SeqIO.parse(aln, "fasta")}
    cod = {}
    for g, a in al.items():
        nt = by_mask.get((g, a.replace("-", "")))
        if nt is None: missing += 1; continue
        ci = 0; cl = []
        for ch in a:
            if ch == "-": cl.append("---")
            else: cl.append(nt[3*ci:3*ci+3]); ci += 1
        cod[g] = cl
    n_og += 1; og_ct = Counter()
    for col in range(len(next(iter(al.values())))):
        vals = [c[col] for c in cod.values() if len(c[col]) == 3 and set(c[col]) <= set("ACGT")]
        for i in range(len(vals)):
            for j in range(i+1, len(vals)):
                a, b = vals[i], vals[j]
                if a == b: pair_same[a] += 1
                else: k = tuple(sorted((a, b))); pair_ex[k] += 1; og_ct[k] += 1
    per_og.append((aln.stem, og_ct[("CAG","GAA")], og_ct[("CAA","CAG")]))
print(f"OGs={n_og}, sequences not matched back to an ORF={missing}")
ref = json.loads((B/"results/03b_pairwise_exchange_summary.json").read_text())
for k, pr in [("CAG_GAG",("CAG","GAG")),("CAG_GAA",("CAG","GAA")),("CAA_GAA",("CAA","GAA")),("CAA_GAG",("CAA","GAG")),("CAG_CAA",("CAA","CAG")),("GAG_GAA",("GAA","GAG"))]:
    print(f"  {k}: rebuilt={pair_ex[pr]}  03b_json={ref[k]}")
tot = lambda c: sum(v for k, v in pair_ex.items() if c in k)
print(f"  total exchanges involving CAG={tot('CAG')}, CAA={tot('CAA')}, GAG={tot('GAG')}")
print("  CAG_to_Glu_frac rebuilt:", round((pair_ex[('CAG','GAG')]+pair_ex[('CAG','GAA')])/tot('CAG'),4), "json:", round(ref['CAG_to_Glu_frac'],4))
# concentration: how many OGs carry the CAG<->GAA and CAG<->CAA pairs
per_og.sort(key=lambda x: -x[1])
print("  OGs with >=1 CAG<->GAA pair:", sum(1 for x in per_og if x[1] > 0), "; top 5 OGs:", per_og[:5])
print("  OGs with >=1 CAG<->CAA pair:", sum(1 for x in per_og if x[2] > 0))
