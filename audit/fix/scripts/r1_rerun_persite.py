#!/usr/bin/env python3
"""R1. Re-run the core codon-meaning assay (scripts/02) with the correct genetic code for
Nasuia and Zinderia (UGA = Trp, code 4) and save a PER-SITE table.

Nothing in scripts/ or results/ is modified. The ORF extractor is imported unchanged from
scripts/02_codon_meaning_and_controls.py, and the DIAMOND parameters, identity/coverage filters,
site-calling rules (T80/T90/T100) and output columns are copied from its analyze_genome().
The only additions are (a) code 4 for the three genomes that need it, (b) the per-site table,
(c) genome-wide GC3 and (d) a TGA diagnostic for the six <250 kb endosymbionts.

Outputs (audit/fix/results/):
  r1_persite.tsv.gz           one row per tracked codon site with >=3 Swiss-Prot homologs
  r1_codon_meaning_all_genomes.tsv   same columns as results/02_codon_meaning_all_genomes.tsv
  r1_fidelity_vs_original.tsv        column-by-column comparison with results/02
  r1_genome_stats.tsv         GC3, codon totals, code used
  r1_tga_diagnostic.tsv       what UGA sites align to, code 11 vs code 4, endosymbionts only
Usage: r1_rerun_persite.py [--only NAME ...] [--threads 4]
"""
import argparse
import gzip
import importlib.util
import subprocess
import sys
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
import pandas as pd
from Bio import SeqIO
from scipy import stats

B = Path(__file__).resolve().parents[3]
OUT = B / "audit/fix/results"
TMP = OUT / "tmp_r1"
OUT.mkdir(parents=True, exist_ok=True)
TMP.mkdir(parents=True, exist_ok=True)

spec = importlib.util.spec_from_file_location("s02", B / "scripts/02_codon_meaning_and_controls.py")
s02 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(s02)  # defines extract_orfs_from_fna(); main() is not run

SPROT_DB = B / "data/sprot/sprot_combined.dmnd"
TRACK = ["CAG", "CAA", "GAG", "GAA"]
TIERS = {"T80": (3, 0.80), "T90": (5, 0.90), "T100": (5, 1.00)}
# Genomes whose UGA codon is Trp. Evidence is written to r1_genetic_code_assignment.tsv by r1b.
CODE4 = {"GCA_000023645.1": "Hodgkinia", "GCA_000147015.1": "Zinderia", "GCF_000442605.1": "Nasuia"}


def run_diamond(faa, tsv, threads):
    subprocess.run([
        "nice", "-n", "15", "diamond", "blastp", "-q", str(faa), "-d", str(SPROT_DB), "-o", str(tsv),
        "--threads", str(threads), "--ultra-sensitive", "-e", "1e-5", "--max-target-seqs", "50",
        "--outfmt", "6", "qseqid", "sseqid", "pident", "length", "qlen", "slen", "qstart", "qend",
        "sstart", "send", "qseq_gapped", "sseq_gapped", "bitscore", "--quiet"], check=True)


def sites_for_genome(name, group, fna, code4, threads, track):
    seqs = [str(r.seq).upper() for r in SeqIO.parse(fna, "fasta")]
    glen = sum(len(s) for s in seqs)
    gc = sum(s.count("G") + s.count("C") for s in seqs) / max(1, glen)
    orfs = s02.extract_orfs_from_fna(fna, code4=code4, min_aa=60)
    orf_nt = {oid: nt for oid, nt, _, _ in orfs}
    glob = Counter()
    for _, nt, _, _ in orfs:
        for i in range(0, len(nt) - 2, 3):
            glob[nt[i:i + 3]] += 1
    tag = f"{name}_{'c4' if code4 else 'c11'}"
    faa, tsv = TMP / f"{tag}.faa", TMP / f"{tag}.tsv"
    with open(faa, "w") as f:
        for oid, _, am, _ in orfs:
            f.write(f">{oid}\n{am}\n")
    run_diamond(faa, tsv, threads)
    res = defaultdict(lambda: defaultdict(list))
    taxa = defaultdict(lambda: defaultdict(set))
    best = defaultdict(lambda: defaultdict(lambda: (-1.0, "", 0)))
    for line in open(tsv):
        p = line.rstrip("\n").split("\t")
        qid, sid, pid = p[0], p[1], float(p[2])
        alen, qlen, slen = int(p[3]), int(p[4]), int(p[5])
        qs, ss = int(p[6]) - 1, int(p[8]) - 1
        qseq, sseq, bits = p[10], p[11], float(p[12])
        if pid < 28.0 or (alen / max(1, min(qlen, slen))) < 0.50:
            continue
        org = sid.split("_")[-1] if "_" in sid else sid
        qpos, spos = qs, ss
        for qc, sc in zip(qseq, sseq):
            if qc != "-":
                if sc != "-" and sc != "X":
                    if org not in taxa[qid][qpos]:
                        taxa[qid][qpos].add(org)
                        res[qid][qpos].append(sc)
                        if bits > best[qid][qpos][0]:
                            best[qid][qpos] = (bits, sid, spos + 1)
                qpos += 1
            if sc != "-":
                spos += 1
    faa.unlink(missing_ok=True)
    tsv.unlink(missing_ok=True)
    recs = []
    for qid, pm in res.items():
        nt = orf_nt[qid]
        for qpos, aas in pm.items():
            cod = nt[3 * qpos:3 * qpos + 3]
            if cod not in track:
                continue
            n = len(aas)
            if n < 3:
                continue
            top, tn = Counter(aas).most_common(1)[0]
            recs.append(dict(genome=name, group=group, code=4 if code4 else 11, orf=qid, orf_aa_len=len(nt) // 3,
                             qpos=qpos, codon=cod, n_hom=n, top_aa=top, top_n=tn, frac=round(tn / n, 4),
                             residues="".join(aas), best_sid=best[qid][qpos][1], best_spos=best[qid][qpos][2]))
    gstats = dict(genome=name, group=group, code=4 if code4 else 11, length_bp=glen, gc=round(gc, 4),
                  n_orfs=len(orfs), n_orfs_matched=len(res),
                  tot_CAG=glob["CAG"], tot_CAA=glob["CAA"], tot_GAG=glob["GAG"], tot_GAA=glob["GAA"],
                  n_codons=sum(glob.values()),
                  gc3=round(sum(v for k, v in glob.items() if k[2] in "GC") / max(1, sum(glob.values())), 4))
    return recs, gstats


def counts_row(name, group, gstats, recs):
    """Re-derives the columns of results/02 from the per-site records (same rules as analyze_genome)."""
    row = {k: gstats[k] for k in ["length_bp", "gc", "n_orfs", "n_orfs_matched", "tot_CAG", "tot_CAA", "tot_GAG", "tot_GAA"]}
    row = {"genome": name, "group": group, **row}
    counts = {t: {c: Counter() for c in TRACK} for t in TIERS}
    for r in recs:
        if r["codon"] not in TRACK:
            continue
        for t, (mh, mf) in TIERS.items():
            if r["n_hom"] >= mh and (r["top_n"] / r["n_hom"]) >= mf:
                counts[t][r["codon"]][r["top_aa"]] += 1
                counts[t][r["codon"]]["_TOTAL"] += 1
    for t in TIERS:
        for c in TRACK:
            row[f"{t}_{c}_tot"], row[f"{t}_{c}_E"], row[f"{t}_{c}_Q"] = (
                counts[t][c]["_TOTAL"], counts[t][c]["E"], counts[t][c]["Q"])
        cag_e, gag_e = counts[t]["CAG"]["E"], counts[t]["GAG"]["E"]
        caa_e, gaa_e = counts[t]["CAA"]["E"], counts[t]["GAA"]["E"]
        row[f"{t}_CAG_over_GAG_at_E"] = round(cag_e / gag_e, 4) if gag_e > 0 else np.nan
        row[f"{t}_CAA_over_GAA_at_E"] = round(caa_e / gaa_e, 4) if gaa_e > 0 else np.nan
        cag_q, caa_q = counts[t]["CAG"]["Q"], counts[t]["CAA"]["Q"]
        row[f"{t}_fisher_CAG_vs_CAA_EQ_p"] = (stats.fisher_exact([[cag_e, cag_q], [caa_e, caa_q]])[1]
                                              if (cag_e + cag_q) > 0 and (caa_e + caa_q) > 0 else np.nan)
        row[f"{t}_fisher_drift_p"] = (stats.fisher_exact([[cag_e, gag_e], [caa_e, gaa_e]], alternative="greater")[1]
                                      if (cag_e + gag_e) > 0 and (caa_e + gaa_e) > 0 else np.nan)
    return row


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--only", nargs="*")
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--suffix", default="")
    a = ap.parse_args()
    targets = []
    for grp, sub in [("clade", "clade"), ("ultra_reduced_ctrl", "ultra_reduced"), ("archaeal_dpann_ctrl", "controls")]:
        for f in sorted((B / "data" / sub).glob("*.fna")):
            targets.append((f.stem, grp, f))
    if a.only:
        targets = [t for t in targets if t[0] in a.only]
    all_sites, rows, gst, tga_rows = [], [], [], []
    for name, grp, f in targets:
        c4 = name in CODE4
        extra = ["TGA"] if grp == "ultra_reduced_ctrl" else []
        print(f"[r1] {grp} {name} code={'4' if c4 else '11'} ...", flush=True)
        recs, gs = sites_for_genome(name, grp, f, c4, a.threads, TRACK + extra)
        all_sites += [r for r in recs if r["codon"] in TRACK]
        gst.append(gs)
        rows.append(counts_row(name, grp, gs, recs))
        r = rows[-1]
        print(f"     T100 CAG E/Q={r['T100_CAG_E']}/{r['T100_CAG_Q']}  CAA E/Q={r['T100_CAA_E']}/{r['T100_CAA_Q']}", flush=True)
        if grp == "ultra_reduced_ctrl":
            # TGA diagnostic: run both codes (primary run already done under the assigned code)
            for mode in (False, True):
                if mode == c4:
                    rr = recs
                else:
                    rr, _ = sites_for_genome(name, grp, f, mode, a.threads, ["TGA"])
                tga = [x for x in rr if x["codon"] == "TGA"]
                tga_rows.append(dict(genome=name, code_run=4 if mode else 11, n_tga_sites_ge3hom=len(tga),
                                     n_top_W=sum(1 for x in tga if x["top_aa"] == "W"),
                                     n_ge5hom_frac80=sum(1 for x in tga if x["n_hom"] >= 5 and x["frac"] >= 0.8),
                                     n_ge5hom_frac80_W=sum(1 for x in tga if x["n_hom"] >= 5 and x["frac"] >= 0.8 and x["top_aa"] == "W"),
                                     top_aa_counts=";".join(f"{k}:{v}" for k, v in Counter(x["top_aa"] for x in tga).most_common(6))))
    sfx = a.suffix
    pd.DataFrame(all_sites).to_csv(OUT / f"r1_persite{sfx}.tsv.gz", sep="\t", index=False)
    pd.DataFrame(rows).to_csv(OUT / f"r1_codon_meaning_all_genomes{sfx}.tsv", sep="\t", index=False)
    pd.DataFrame(gst).to_csv(OUT / f"r1_genome_stats{sfx}.tsv", sep="\t", index=False)
    if tga_rows:
        pd.DataFrame(tga_rows).to_csv(OUT / f"r1_tga_diagnostic{sfx}.tsv", sep="\t", index=False)
    print("[r1] done", flush=True)


if __name__ == "__main__":
    main()
