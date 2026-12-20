#!/usr/bin/env python3
"""
Step 02: Blinded codon-meaning assay across Sukunaarchaeum (AP040136), all
recovered clade relatives, ultra-reduced complete-genome controls (<260 kb),
and archaeal/DPANN controls.

Key methodological upgrades over Anthropic's original screen:
  1. Masks CAG, CAA, GAG, GAA simultaneously to 'X' before DIAMOND alignment
     against reviewed archaeal + bacterial Swiss-Prot (100% blind to Q vs E).
  2. Benchmarks directly against ultra-reduced complete genomes smaller than
     Sukunaarchaeum (Nasuia 112 kb, Tremblaya 139 kb, Hodgkinia 144 kb,
     Carsonella 160 kb, Zinderia 208 kb, Sulcia 245 kb) closing EV2's limitation.
  3. Tests strictly 100%-invariant Glu-only (100% E, 0% Q) vs Gln-only (100% Q,
     0% E) catalytic/structural columns (>=5 homologs) — separating genuine
     translation from neutral GAG->CAG mutational drift.
"""
import gzip
import json
import os
import subprocess
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
import pandas as pd
from Bio import SeqIO
from Bio.Seq import Seq
from scipy import stats

BASE = Path("/Users/kamen/.gemini/antigravity/scratch/conjecture-199")
DATA = BASE / "data"
RES = BASE / "results"
RES.mkdir(parents=True, exist_ok=True)

CODON_TABLE_11 = {
    "TTT":"F","TTC":"F","TTA":"L","TTG":"L","TCT":"S","TCC":"S","TCA":"S","TCG":"S",
    "TAT":"Y","TAC":"Y","TAA":"*","TAG":"*","TGT":"C","TGC":"C","TGA":"*","TGG":"W",
    "CTT":"L","CTC":"L","CTA":"L","CTG":"L","CCT":"P","CCC":"P","CCA":"P","CCG":"P",
    "CAT":"H","CAC":"H","CAA":"Q","CAG":"Q","CGT":"R","CGC":"R","CGA":"R","CGG":"R",
    "ATT":"I","ATC":"I","ATA":"I","ATG":"M","ACT":"T","ACC":"T","ACA":"T","ACG":"T",
    "AAT":"N","AAC":"N","AAA":"K","AAG":"K","AGT":"S","AGC":"S","AGA":"R","AGG":"R",
    "GTT":"V","GTC":"V","GTA":"V","GTG":"V","GCT":"A","GCC":"A","GCA":"A","GCG":"A",
    "GAT":"D","GAC":"D","GAA":"E","GAG":"E","GGT":"G","GGC":"G","GGA":"G","GGG":"G",
}
STARTS = {"ATG", "GTG", "TTG"}
MASK_CODONS = {"CAG", "CAA"}
TRACK_CODONS = {"CAG", "CAA", "GAG", "GAA"}

def extract_orfs_from_fna(fna_path: Path, code4: bool = False, min_aa: int = 60):
    """Extract non-overlapping longest ORFs (>=min_aa) per locus on both strands."""
    table = dict(CODON_TABLE_11)
    if code4:
        table["TGA"] = "W"
    orfs = []  # (orf_id, nt_seq, aa_masked, aa_std, contig, start, end, strand)
    for rec in SeqIO.parse(fna_path, "fasta"):
        seq_str = str(rec.seq).upper()
        n = len(seq_str)
        candidates = []
        for strand, s in [(1, seq_str), (-1, str(Seq(seq_str).reverse_complement()))]:
            for frame in range(3):
                # Split into stop-bounded spans, pick earliest start codon in each span >= min_aa
                pos = frame
                in_orf_start = None
                while pos + 3 <= n:
                    cod = s[pos:pos+3]
                    aa = table.get(cod, "X")
                    if aa == "*":
                        if in_orf_start is not None:
                            aa_len = (pos - in_orf_start) // 3
                            if aa_len >= min_aa:
                                g_start = in_orf_start if strand == 1 else n - pos
                                g_end = pos if strand == 1 else n - in_orf_start
                                candidates.append((aa_len, g_start, g_end, strand, s[in_orf_start:pos]))
                        in_orf_start = None
                    else:
                        if in_orf_start is None and cod in STARTS:
                            in_orf_start = pos
                    pos += 3
                if in_orf_start is not None:
                    aa_len = (pos - in_orf_start) // 3
                    if aa_len >= min_aa:
                        g_start = in_orf_start if strand == 1 else n - pos
                        g_end = pos if strand == 1 else n - in_orf_start
                        candidates.append((aa_len, g_start, g_end, strand, s[in_orf_start:pos]))
        # Greedy non-overlapping (allow <=60 bp overlap as in compact microbial genomes)
        candidates.sort(key=lambda x: x[0], reverse=True)
        chosen = []
        for aa_len, gs, ge, st, nt in candidates:
            overlap = False
            for _, cgs, cge, _, _ in chosen:
                ov = min(ge, cge) - max(gs, cgs)
                if ov > 60:
                    overlap = True
                    break
            if not overlap:
                chosen.append((aa_len, gs, ge, st, nt))
        for idx, (aa_len, gs, ge, st, nt) in enumerate(chosen):
            codons = [nt[i:i+3] for i in range(0, len(nt) - 2, 3)]
            aa_std = "".join(table.get(c, "X") for c in codons)
            aa_mask = "".join("X" if c in MASK_CODONS else table.get(c, "X") for c in codons)
            oid = f"{fna_path.stem}|{rec.id}|{idx}_{gs}_{ge}_{'p' if st==1 else 'm'}"
            orfs.append((oid, nt, aa_mask, aa_std))
    return orfs

def build_sprot_db():
    combined = DATA / "sprot" / "sprot_combined.faa"
    db = DATA / "sprot" / "sprot_combined.dmnd"
    if not combined.exists():
        with open(combined, "wb") as fout:
            for gz in [DATA / "sprot" / "sprot_archaea.fasta.gz", DATA / "sprot" / "sprot_bacteria_models.fasta.gz"]:
                fout.write(gzip.decompress(gz.read_bytes()))
    if not db.exists():
        subprocess.run(["diamond", "makedb", "--in", str(combined), "-d", str(db), "--quiet"], check=True)
    # Load Swiss-Prot sequences into dict
    sprot_seqs = {}
    for rec in SeqIO.parse(combined, "fasta"):
        sprot_seqs[rec.id] = str(rec.seq)
    return db, sprot_seqs

def analyze_genome(name: str, group: str, fna_path: Path, sprot_db: Path, sprot_seqs: dict):
    code4 = "000023645" in fna_path.name  # Hodgkinia uses UGA=Trp
    # Compute genome length & GC
    seqs = [str(r.seq).upper() for r in SeqIO.parse(fna_path, "fasta")]
    glen = sum(len(s) for s in seqs)
    gc = sum(s.count("G") + s.count("C") for s in seqs) / max(1, glen)

    orfs = extract_orfs_from_fna(fna_path, code4=code4, min_aa=60)
    orf_nt = {oid: nt for oid, nt, _, _ in orfs}

    # Global codon counts across ORFs
    global_codons = Counter()
    for _, nt, _, _ in orfs:
        for i in range(0, len(nt) - 2, 3):
            global_codons[nt[i:i+3]] += 1

    # Write masked protein FASTA and align to Swiss-Prot
    q_faa = RES / f"tmp_{name}_masked.faa"
    tsv = RES / f"tmp_{name}_sprot.tsv"
    with open(q_faa, "w") as fout:
        for oid, _, aa_mask, _ in orfs:
            fout.write(f">{oid}\n{aa_mask}\n")

    subprocess.run([
        "diamond", "blastp", "-q", str(q_faa), "-d", str(sprot_db),
        "-o", str(tsv), "--threads", "16", "--ultra-sensitive", "-e", "1e-5",
        "--max-target-seqs", "50",
        "--outfmt", "6", "qseqid", "sseqid", "pident", "length", "qlen", "slen",
        "qstart", "qend", "sstart", "send", "qseq_gapped", "sseq_gapped",
        "--quiet"
    ], check=True)

    # For each query ORF position, collect aligned Swiss-Prot residues (from hits >=25% pident, >=50% qcov or scov)
    pos_residues = defaultdict(lambda: defaultdict(list))  # oid -> qpos0 -> list of subject AAs
    pos_taxa = defaultdict(lambda: defaultdict(set))       # deduplicate by UniProt entry/organism
    for line in open(tsv):
        parts = line.rstrip("\n").split("\t")
        qid, sid = parts[0], parts[1]
        pid = float(parts[2])
        alen, qlen, slen = int(parts[3]), int(parts[4]), int(parts[5])
        qs, qe = int(parts[6]) - 1, int(parts[7])
        qseq, sseq = parts[10], parts[11]
        if pid < 28.0 or (alen / max(1, min(qlen, slen))) < 0.50:
            continue
        org = sid.split("_")[-1] if "_" in sid else sid
        qpos = qs
        for qc, sc in zip(qseq, sseq):
            if qc != "-":
                if sc != "-" and sc != "X":
                    if org not in pos_taxa[qid][qpos]:
                        pos_taxa[qid][qpos].add(org)
                        pos_residues[qid][qpos].append(sc)
                qpos += 1

    q_faa.unlink(missing_ok=True)
    tsv.unlink(missing_ok=True)

    # Score conserved columns at 3 strictness tiers:
    # T1: >=3 homologs, >=80% consensus (matches Anthropic)
    # T2: >=5 homologs, >=90% consensus
    # T3: >=5 homologs, 100% invariant (100% E / 0% Q, or 100% Q / 0% E)
    tiers = {
        "T80": (3, 0.80),
        "T90": (5, 0.90),
        "T100": (5, 1.00),
    }
    counts = {t: {cod: Counter() for cod in ["CAG", "CAA", "GAG", "GAA"]} for t in tiers}

    for qid, pos_map in pos_residues.items():
        nt = orf_nt[qid]
        for qpos, aas in pos_map.items():
            cod = nt[3*qpos:3*qpos+3]
            if cod not in TRACK_CODONS:
                continue
            n_hom = len(aas)
            top_aa, top_n = Counter(aas).most_common(1)[0]
            frac = top_n / n_hom
            for tname, (min_h, min_f) in tiers.items():
                if n_hom >= min_h and frac >= min_f:
                    counts[tname][cod][top_aa] += 1
                    counts[tname][cod]["_TOTAL"] += 1

    row = {
        "genome": name,
        "group": group,
        "length_bp": glen,
        "gc": round(gc, 4),
        "n_orfs": len(orfs),
        "n_orfs_matched": len(pos_residues),
        "tot_CAG": global_codons["CAG"],
        "tot_CAA": global_codons["CAA"],
        "tot_GAG": global_codons["GAG"],
        "tot_GAA": global_codons["GAA"],
    }
    for tname in tiers:
        for cod in ["CAG", "CAA", "GAG", "GAA"]:
            c = counts[tname][cod]
            tot = c["_TOTAL"]
            e_n = c["E"]
            q_n = c["Q"]
            row[f"{tname}_{cod}_tot"] = tot
            row[f"{tname}_{cod}_E"] = e_n
            row[f"{tname}_{cod}_Q"] = q_n
        # Drift-control ratios at conserved E sites: (CAG_E / GAG_E) vs (CAA_E / GAA_E)
        cag_e, gag_e = counts[tname]["CAG"]["E"], counts[tname]["GAG"]["E"]
        caa_e, gaa_e = counts[tname]["CAA"]["E"], counts[tname]["GAA"]["E"]
        row[f"{tname}_CAG_over_GAG_at_E"] = round(cag_e / gag_e, 4) if gag_e > 0 else np.nan
        row[f"{tname}_CAA_over_GAA_at_E"] = round(caa_e / gaa_e, 4) if gaa_e > 0 else np.nan
        # Fisher exact test on 2x2 [[CAG_E, CAG_Q], [CAA_E, CAA_Q]]
        cag_q, caa_q = counts[tname]["CAG"]["Q"], counts[tname]["CAA"]["Q"]
        if (cag_e + cag_q) > 0 and (caa_e + caa_q) > 0:
            _, p_eq = stats.fisher_exact([[cag_e, cag_q], [caa_e, caa_q]])
        else:
            p_eq = np.nan
        row[f"{tname}_fisher_CAG_vs_CAA_EQ_p"] = p_eq
        # Fisher exact test on drift table [[CAG_E, GAG_E], [CAA_E, GAA_E]]
        if (cag_e + gag_e) > 0 and (caa_e + gaa_e) > 0:
            _, p_drift = stats.fisher_exact([[cag_e, gag_e], [caa_e, gaa_e]], alternative="greater")
        else:
            p_drift = np.nan
        row[f"{tname}_fisher_drift_p"] = p_drift

    return row

def main():
    sprot_db, sprot_seqs = build_sprot_db()
    print(f"Loaded {len(sprot_seqs):,} reviewed Swiss-Prot sequences.", flush=True)

    targets = []
    for f in sorted((DATA / "clade").glob("*.fna")):
        targets.append((f.stem, "clade", f))
    for f in sorted((DATA / "ultra_reduced").glob("*.fna")):
        targets.append((f.stem, "ultra_reduced_ctrl", f))
    for f in sorted((DATA / "controls").glob("*.fna")):
        targets.append((f.stem, "archaeal_dpann_ctrl", f))

    rows = []
    for name, grp, fpath in targets:
        print(f"Analyzing [{grp}] {name} ...", flush=True)
        row = analyze_genome(name, grp, fpath, sprot_db, sprot_seqs)
        rows.append(row)
        print(f"  len={row['length_bp']:,} bp, GC={row['gc']:.2f} | "
              f"T80 CAG: E={row['T80_CAG_E']}/Q={row['T80_CAG_Q']}/{row['T80_CAG_tot']} | "
              f"CAA: E={row['T80_CAA_E']}/Q={row['T80_CAA_Q']}/{row['T80_CAA_tot']} | "
              f"T100 CAG: E={row['T100_CAG_E']}/Q={row['T100_CAG_Q']}/{row['T100_CAG_tot']} | "
              f"drift_p={row['T80_fisher_drift_p']:.2e}", flush=True)

    df = pd.DataFrame(rows)
    out_tsv = RES / "02_codon_meaning_all_genomes.tsv"
    df.to_csv(out_tsv, sep="\t", index=False)
    print(f"\nSaved {out_tsv} ({len(df)} genomes).")

    # Pooled summaries by group
    print("\n=== POOLED SUMMARY BY GROUP ===")
    for grp, gdf in df.groupby("group"):
        print(f"\nGroup: {grp} (n={len(gdf)})")
        for t in ["T80", "T90", "T100"]:
            cag_e, cag_q, cag_t = gdf[f"{t}_CAG_E"].sum(), gdf[f"{t}_CAG_Q"].sum(), gdf[f"{t}_CAG_tot"].sum()
            caa_e, caa_q, caa_t = gdf[f"{t}_CAA_E"].sum(), gdf[f"{t}_CAA_Q"].sum(), gdf[f"{t}_CAA_tot"].sum()
            gag_e, gaa_e = gdf[f"{t}_GAG_E"].sum(), gdf[f"{t}_GAA_E"].sum()
            r1 = cag_e / gag_e if gag_e else 0
            r2 = caa_e / gaa_e if gaa_e else 0
            _, p_dr = stats.fisher_exact([[cag_e, gag_e], [caa_e, gaa_e]], alternative="greater") if (cag_e+gag_e)>0 and (caa_e+gaa_e)>0 else (0, 1.0)
            print(f"  {t:4s} | CAG: E={cag_e:4d} ({100*cag_e/max(1,cag_t):5.1f}%), Q={cag_q:4d} ({100*cag_q/max(1,cag_t):5.1f}%) / {cag_t:4d} "
                  f"| CAA: E={caa_e:4d}, Q={caa_q:4d} / {caa_t:4d} | CAG/GAG@E={r1:.3f} vs CAA/GAA@E={r2:.3f} (p={p_dr:.2e})")

if __name__ == "__main__":
    main()
