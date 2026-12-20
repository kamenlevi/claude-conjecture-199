#!/usr/bin/env python3
"""
Step 04: Origin of Sukunaarchaeum-clade tRNA(CUG) (IQ-TREE 3 ML phylogeny with
anticodon positions 34-36 masked + AU topology test), exact Sprinzl identity-
element & Follow-up #1 (51:63 EF-1a tuning pair) audit, AND structural active-
site / domain audit of GatD, GatE, and GluRS vs PDB-characterized archaeal
orthologs (resolving EV3 and EV4 limitations).
"""
import gzip
import io
import json
import re
import subprocess
from collections import Counter, defaultdict
from pathlib import Path

import pandas as pd
from Bio import SeqIO
from Bio.Seq import Seq

BASE = Path("/Users/kamen/.gemini/antigravity/scratch/conjecture-199")
DATA = BASE / "data"
CLADE = DATA / "clade"
CTRL = DATA / "controls"
RES = BASE / "results"
TRNA_DIR = RES / "trna_gatde"
TRNA_DIR.mkdir(parents=True, exist_ok=True)

WC_PAIRS = {("A","T"),("T","A"),("G","C"),("C","G"),("G","T"),("T","G")}
STRICT_WC = {("A","T"),("T","A"),("G","C"),("C","G")}

def score_cloverleaf(seq73_cand: str):
    """Given a ~70-80 nt DNA sequence (5'->3'), find the canonical 7-bp acceptor
    stem (pos 1-7 pairing with pos 66-72, discriminator at 73), anticodon loop
    with CUG/UUG/CUC/UUC at positions 34-36, and T-stem (pos 49-53 pairing with
    pos 61-65, specifically T-loop TTC[A/G]A...)."""
    s = seq73_cand.upper().replace("U", "T")
    # Locate conserved T-loop motif: GTTC[A/G/C/T]A[A/C/T][T/C]C or TTC[A/G]A (positions 53-61)
    # In standard tRNA: pos 53=G, 54=T, 55=T, 56=C, 57=A/G, 58=A, 59=A/G/C/T, 60=C/T, 61=C
    best = None
    for m in re.finditer(r"G?TTC[AGCT]{5}C", s):
        # T54 is at index of 'TTC'
        t54 = m.start() + (1 if s[m.start()] == "G" else 0)
        # Standard spacing: 54..60 is 7-nt T-loop, 61..65 is 5-nt T-stem 3', 66..72 is 7-nt acceptor 3', 73 is discriminator
        p61 = t54 + 7
        p65 = p61 + 4
        p66 = p65 + 1
        p72 = p66 + 6
        p73 = p72 + 1
        if p73 >= len(s):
            continue
        # T-stem 5' is 49..53 -> t54-5 .. t54-1
        p49 = t54 - 5
        p53 = t54 - 1
        if p49 < 35:
            continue
        # Try acceptor 5' start p1 in 0..12 maximizing acceptor-stem base pairing with p66..p72
        for p1 in range(0, min(15, max(1, len(s) - 68))):
            acc5 = s[p1:p1+7]
            acc3 = s[p66:p72+1][::-1]  # 72..66
            acc_wc = sum(1 for a, b in zip(acc5, acc3) if (a, b) in WC_PAIRS)
            t5 = s[p49:p53+1]
            t3 = s[p61:p65+1][::-1]    # 65..61
            t_wc = sum(1 for a, b in zip(t5, t3) if (a, b) in WC_PAIRS)
            if acc_wc < 5 or t_wc < 4:
                continue
            # Search anticodon stem-loop between p1+25 and p49-6: 5-bp stem around 7-nt loop (32..38, with T33, anticodon 34..36, R37)
            for ac_pos in range(p1 + 30, p49 - 10):
                ac = s[ac_pos:ac_pos+3]
                if ac not in {"CTG", "TTG", "CTC", "TTC"}:
                    continue
                if s[ac_pos - 1] != "T":  # conserved U33
                    continue
                # Anticodon stem: 27..31 (ac_pos-7..ac_pos-3) pairs with 39..43 (ac_pos+5..ac_pos+9)
                ac5 = s[ac_pos-7:ac_pos-2]
                ac3 = s[ac_pos+5:ac_pos+10][::-1]
                ac_wc = sum(1 for a, b in zip(ac5, ac3) if (a, b) in WC_PAIRS)
                if ac_wc < 3:
                    continue
                score = acc_wc * 3 + t_wc * 3 + ac_wc * 2
                if best is None or score > best["score"]:
                    best = {
                        "score": score,
                        "anticodon": ac.replace("T", "U"),
                        "seq_1_73": s[p1:p73+1],
                        "acc_wc": acc_wc,
                        "t_wc": t_wc,
                        "ac_wc": ac_wc,
                        "p1_72": f"{s[p1]}:{s[p72]}".replace("T", "U"),
                        "p2_71": f"{s[p1+1]}:{s[p72-1]}".replace("T", "U"),
                        "p3_70": f"{s[p1+2]}:{s[p72-2]}".replace("T", "U"),
                        "disc73": s[p73].replace("T", "U"),
                        "p51_63": f"{s[p49+2]}:{s[p65-2]}".replace("T", "U"),
                        "p50_64": f"{s[p49+1]}:{s[p65-1]}".replace("T", "U"),
                        "p49_65": f"{s[p49]}:{s[p65]}".replace("T", "U"),
                        "p52_62": f"{s[p49+3]}:{s[p65-3]}".replace("T", "U"),
                        "p37": s[ac_pos+3].replace("T", "U"),
                        "p38": s[ac_pos+4].replace("T", "U"),
                        "d_arm_len": (ac_pos - 7) - (p1 + 7),
                        "seq_masked_ac": s[p1:ac_pos] + "NNN" + s[ac_pos+3:p73+1],
                    }
    return best

def find_gln_glu_trnas_in_genome(genome_name: str, fna_path: Path, seed_fa: Path):
    """Use blastn against archaeal Gln/Glu tRNA seeds + structural cloverleaf
    parsing to extract all tRNA-Gln(CUG/UUG) and tRNA-Glu(CUC/UUC) genes."""
    out_tsv = TRNA_DIR / f"tmp_{genome_name}_blastn.tsv"
    subprocess.run([
        "blastn", "-task", "blastn", "-query", str(seed_fa), "-subject", str(fna_path),
        "-evalue", "1e-3", "-word_size", "7", "-dust", "no",
        "-outfmt", "6 sseqid sstart send bitscore pident", "-out", str(out_tsv)
    ], check=True, capture_output=True)

    seqs = {r.id: str(r.seq).upper() for r in SeqIO.parse(fna_path, "fasta")}
    loci = []
    for line in open(out_tsv):
        sid, ss, se, bs, pid = line.strip().split("\t")
        ss, se = int(ss), int(se)
        strand = 1 if ss <= se else -1
        lo, hi = min(ss, se) - 1, max(ss, se)
        # Deduplicate overlapping hits
        if any(sid == l[0] and strand == l[3] and min(hi, l[2]) - max(lo, l[1]) > 20 for l in loci):
            continue
        loci.append((sid, lo, hi, strand, float(bs)))
    out_tsv.unlink(missing_ok=True)

    found = []
    for sid, lo, hi, strand, bs in loci:
        full = seqs[sid]
        pad_lo = max(0, lo - 15)
        pad_hi = min(len(full), hi + 15)
        sub = full[pad_lo:pad_hi]
        if strand == -1:
            sub = str(Seq(sub).reverse_complement())
        parsed = score_cloverleaf(sub)
        if parsed:
            parsed["genome"] = genome_name
            parsed["contig"] = sid
            parsed["start"] = lo
            parsed["end"] = hi
            parsed["strand"] = "+" if strand == 1 else "-"
            found.append(parsed)
    # Deduplicate identical sequences per genome
    uniq = {}
    for item in found:
        key = (item["anticodon"], item["seq_1_73"])
        if key not in uniq or item["score"] > uniq[key]["score"]:
            uniq[key] = item
    return list(uniq.values())

def audit_gatde_and_glurs():
    """Audit GatD, GatE, and GluRS in AP040136 + clade genomes against
    PDB-characterized archaeal Swiss-Prot orthologs (Methanothermobacter
    2D6F, Pyrococcus abyssi 1ZQ1, Methanocaldococcus, etc.)."""
    print("\n=== AUDITING GatD, GatE, AND GluRS AGAINST STRUCTURAL ARCHAEAL REFERENCES ===", flush=True)
    # Extract reviewed archaeal GatD, GatE, and GluRS (SYE) from local sprot_archaea.fasta.gz
    sp_arc = gzip.decompress((DATA / "sprot" / "sprot_archaea.fasta.gz").read_bytes()).decode()
    refs = {"GATD": [], "GATE": [], "SYE": []}
    for rec in SeqIO.parse(io.StringIO(sp_arc), "fasta"):
        for k in refs:
            if f"|{k}_" in rec.id:
                refs[k].append(rec)
    for k, v in refs.items():
        print(f"  Swiss-Prot archaeal {k} references: {len(v)}", flush=True)

    # Extract AP040136 GatE, GatD, GatB, GatA, GluRS
    gb = SeqIO.read(CLADE / "AP040136.gbk", "genbank")
    suk_prots = {}
    for f in gb.features:
        if f.type == "CDS":
            prod = f.qualifiers.get("product", [""])[0]
            tr = f.qualifiers.get("translation", [""])[0]
            if "amidotransferase subunit E" in prod:
                suk_prots["GATE"] = tr
            elif "amidotransferase subunit D" in prod:
                suk_prots["GATD"] = tr
            elif "Glutamate--tRNA ligase" in prod:
                suk_prots["SYE"] = tr

    # Also find clade orthologs of GatD, GatE, GluRS across recovered clade genomes via tblastn
    clade_hits = {k: [("AP040136", suk_prots[k])] for k in suk_prots}
    for k, seq in suk_prots.items():
        qfa = TRNA_DIR / f"suk_{k}.faa"
        qfa.write_text(f">AP040136_{k}\n{seq}\n")
        for fna in sorted(CLADE.glob("*.fna")):
            if fna.stem == "AP040136":
                continue
            r = subprocess.run([
                "tblastn", "-query", str(qfa), "-subject", str(fna),
                "-evalue", "1e-5", "-max_target_seqs", "1",
                "-outfmt", "6 sseqid pident length bitscore sstart send sseq"
            ], capture_output=True, text=True)
            if r.stdout.strip():
                line = r.stdout.strip().splitlines()[0].split("\t")
                sseq = line[6].replace("-", "").replace("*", "")
                if len(sseq) >= 150:
                    clade_hits[k].append((fna.stem, sseq))
                    print(f"  Clade {k} in {fna.stem}: pid={line[1]}%, len={line[2]}, bits={line[3]}", flush=True)

    # Align Sukunaarchaeum + clade GatD, GatE, GluRS with canonical PDB archaeal references
    # Specifically include GATD_METTH / GATE_METTH (PDB 2D6F: Methanothermobacter thermautotrophicus!)
    # and GATD_PYRAB / GATE_PYRAB (PDB 1ZQ1: Pyrococcus abyssi!) and SYE_METTH / SYE_METJA / SYE_ARCFU
    audit_results = {}
    for k in ["GATD", "GATE", "SYE"]:
        # Pick ~12 diverse Swiss-Prot archaea including METTH, PYRAB, METJA, ARCFU, NANOE
        prio_orgs = ["METTH", "PYRAB", "PYRHO", "METJA", "ARCFU", "THEKO", "SACS2", "HALSA", "NANEQ", "IGNH4"]
        chosen_refs = []
        seen = set()
        for org in prio_orgs:
            for r in refs[k]:
                if r.id.endswith("_" + org) and r.id not in seen:
                    chosen_refs.append(r)
                    seen.add(r.id)
        for r in refs[k]:
            if len(chosen_refs) >= 15:
                break
            if r.id not in seen:
                chosen_refs.append(r)
                seen.add(r.id)

        in_fa = TRNA_DIR / f"{k}_for_aln.faa"
        aln_fa = TRNA_DIR / f"{k}_aligned.faa"
        with open(in_fa, "w") as fout:
            for gname, seq in clade_hits[k]:
                fout.write(f">CLADE_{gname}_{k}\n{seq}\n")
            for r in chosen_refs:
                fout.write(f">{r.id}\n{str(r.seq)}\n")
        res = subprocess.run(["mafft", "--quiet", "--localpair", "--maxiterate", "1000", str(in_fa)], capture_output=True, text=True, check=True)
        aln_fa.write_text(res.stdout)

        # Map canonical PDB reference coordinates to Sukunaarchaeum & clade!
        alns = {r.id: str(r.seq) for r in SeqIO.parse(aln_fa, "fasta")}
        # Find Methanothermobacter (METTH) or Pyrococcus (PYRAB) reference
        ref_id = next((rid for rid in alns if "METTH" in rid), next((rid for rid in alns if "PYRAB" in rid), next(iter(alns))))
        ref_aln = alns[ref_id]
        # Build 1-based ref_pos -> aln_col map
        ref2col = {}
        rpos = 0
        for col, ch in enumerate(ref_aln):
            if ch != "-":
                rpos += 1
                ref2col[rpos] = col

        suk_aln = alns[f"CLADE_AP040136_{k}"]
        # Compute region-by-region coverage and identity along ref_id
        # Also check exact conserved catalytic residues (100% conserved across all chosen_refs!)
        ref_only_ids = [r.id for r in chosen_refs]
        inv_cols = []
        for col in range(len(ref_aln)):
            col_aas = [alns[rid][col] for rid in ref_only_ids if alns[rid][col] != "-"]
            if len(col_aas) >= int(0.85 * len(ref_only_ids)):
                top, cnt = Counter(col_aas).most_common(1)[0]
                if cnt / len(col_aas) >= 0.90:
                    # Find ref residue number if present
                    inv_cols.append((col, top, suk_aln[col]))

        matched_inv = sum(1 for _, top, suk_ch in inv_cols if suk_ch == top)
        gapped_inv = sum(1 for _, _, suk_ch in inv_cols if suk_ch == "-")
        print(f"\n  [{k}] Reference: {ref_id} (len={rpos} aa) vs AP040136 (len={len(suk_prots[k])} aa)", flush=True)
        print(f"    >=90%-conserved archaeal columns: {len(inv_cols)} | AP040136 exact match: {matched_inv}/{len(inv_cols)} ({100*matched_inv/max(1,len(inv_cols)):.1f}%), gapped: {gapped_inv}", flush=True)

        # Domain-window coverage along reference (5 equal bins / structural domains)
        # For GATE (METTH 618 aa): Cradle/Amidase 1-300, Helical/Linker 301-410, Tail/A1:U72-sensing domain 411-618 (PDB 2D6F!)
        # For GATD (METTH 437 aa): N-term/connector 1-140, Asparaginase/Glutaminase core 141-437 (catalytic Thr101/Thr177/Lys252 etc.)
        if k == "GATE":
            # Oshikane et al. 2006 Science (PDB 2D6F, M. thermautotrophicus GatE, 619 aa):
            # Cradle/catalytic domain: ~1-300 (Mg2+/ATP binding Glu12, His15, Glu126, Glu155, Lys210, etc.)
            # Helical domain: ~301-415
            # Tail domain (recognizes D-loop & A1:U72 of tRNA-Gln!): ~416-619
            windows = [("Cradle/Catalytic (1-300)", 1, 300), ("Helical/Linker (301-415)", 301, 415), ("Tail/tRNA-binding (416-end)", 416, rpos)]
        elif k == "GATD":
            # M. thermautotrophicus GatD (PDB 2D6F): N-term 1-120, Glutaminase/Asparaginase domain 121-end
            windows = [("N-term connector (1-120)", 1, 120), ("Glutaminase core (121-end)", 121, rpos)]
        else:
            # Archaeal GluRS (SYE): Catalytic Rossmann 1-250, Stem-contact/Linker 251-350, Anticodon-binding C-term 351-end
            windows = [("Catalytic Rossmann (1-250)", 1, 250), ("Linker/Stem-contact (251-350)", 251, 350), ("Anticodon-binding C-term (351-end)", 351, rpos)]

        win_stats = []
        for wname, wstart, wend in windows:
            wcols = [ref2col[p] for p in range(wstart, min(wend, rpos) + 1) if p in ref2col]
            nongap = sum(1 for c in wcols if suk_aln[c] != "-")
            ident = sum(1 for c in wcols if suk_aln[c] == ref_aln[c] and suk_aln[c] != "-")
            win_inv = [(c, top, suk_ch) for c, top, suk_ch in inv_cols if c in set(wcols)]
            win_inv_m = sum(1 for _, top, sc in win_inv if sc == top)
            print(f"    Window {wname:34s}: coverage={100*nongap/len(wcols):5.1f}%, id_vs_ref={100*ident/len(wcols):5.1f}%, conserved_match={win_inv_m}/{len(win_inv)}", flush=True)
            win_stats.append({
                "window": wname, "ref_len": len(wcols),
                "coverage_pct": round(100*nongap/len(wcols), 1),
                "ident_pct": round(100*ident/len(wcols), 1),
                "conserved_matched": win_inv_m, "conserved_total": len(win_inv)
            })
        audit_results[k] = {
            "ref": ref_id, "ref_len": rpos, "sukuna_len": len(suk_prots[k]),
            "n_clade_orthologs": len(clade_hits[k]),
            "conserved_matched": matched_inv, "conserved_total": len(inv_cols),
            "conserved_gapped": gapped_inv, "windows": win_stats
        }
    (RES / "04_gatde_glurs_audit.json").write_text(json.dumps(audit_results, indent=2))

def main():
    # 1. Build seed FASTA from AP040136's 4 verified Gln/Glu tRNAs + reference archaeal tRNAs
    gb = SeqIO.read(CLADE / "AP040136.gbk", "genbank")
    seeds = []
    for f in gb.features:
        if f.type == "tRNA":
            prod = f.qualifiers.get("product", [""])[0]
            if "Gln" in prod or "Glu" in prod:
                seq = str(f.extract(gb.seq)).upper()
                seeds.append((f"AP040136_{prod}_{f.location.start}", seq))

    # Add M. jannaschii (GCF_000091665.1) & N. equitans (GCA_000008085.1) GFF tRNAs as extra seeds
    for ctrl_acc in ["GCF_000091665.1", "GCA_000008085.1", "GCF_000016525.1", "GCF_000017185.1"]:
        gff = CTRL / f"{ctrl_acc}.gff"
        fna = CTRL / f"{ctrl_acc}.fna"
        if not (gff.exists() and fna.exists()):
            continue
        seqs = {r.id: str(r.seq).upper() for r in SeqIO.parse(fna, "fasta")}
        for line in open(gff):
            if line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) >= 9 and parts[2] == "tRNA" and ("tRNA-Gln" in parts[8] or "tRNA-Glu" in parts[8]):
                sid, s, e, st = parts[0], int(parts[3]) - 1, int(parts[4]), parts[6]
                sub = seqs[sid][s:e]
                if st == "-":
                    sub = str(Seq(sub).reverse_complement())
                lbl = "Gln" if "tRNA-Gln" in parts[8] else "Glu"
                seeds.append((f"{ctrl_acc}_{lbl}_{s}", sub))

    seed_fa = TRNA_DIR / "trna_seeds.fna"
    with open(seed_fa, "w") as fout:
        for sid, seq in seeds:
            fout.write(f">{sid}\n{seq}\n")
    print(f"Built tRNA seed FASTA with {len(seeds)} archaeal Gln/Glu tRNAs.", flush=True)

    # 2. Scan all clade genomes + all archaeal/DPANN control genomes
    all_trnas = []
    for fna in sorted(CLADE.glob("*.fna")):
        hits = find_gln_glu_trnas_in_genome(fna.stem, fna, seed_fa)
        for h in hits:
            h["group"] = "clade"
        all_trnas.extend(hits)
        print(f"  [clade] {fna.stem}: found {len(hits)} Gln/Glu tRNAs -> {[(h['anticodon'], h['p1_72'], h['p51_63']) for h in hits]}", flush=True)

    for fna in sorted(CTRL.glob("*.fna")):
        hits = find_gln_glu_trnas_in_genome(fna.stem, fna, seed_fa)
        for h in hits:
            h["group"] = "archaeal_ctrl"
        all_trnas.extend(hits)

    # Also include AP040136 & control GFF-annotated Gln/Glu tRNAs directly so none are missed by blastn!
    for sid, seq in seeds:
        parsed = score_cloverleaf(seq)
        if parsed:
            gname = sid.split("_")[0] if sid.startswith("AP") else "_".join(sid.split("_")[:2])
            parsed["genome"] = gname
            parsed["contig"] = sid
            parsed["start"] = 0
            parsed["end"] = len(seq)
            parsed["strand"] = "+"
            parsed["group"] = "clade" if sid.startswith("AP040136") else "archaeal_ctrl"
            all_trnas.append(parsed)

    # Deduplicate by (group, genome, anticodon, seq_1_73)
    seen_t = set()
    dedup_trnas = []
    for t in all_trnas:
        k = (t["group"], t["genome"], t["anticodon"], t["seq_1_73"])
        if k not in seen_t:
            seen_t.add(k)
            dedup_trnas.append(t)
    all_trnas = dedup_trnas

    df = pd.DataFrame(all_trnas)
    df.to_csv(RES / "04_trna_identity_elements.tsv", sep="\t", index=False)
    print(f"\nSaved {len(df)} total Gln/Glu tRNAs to 04_trna_identity_elements.tsv", flush=True)

    print("\n=== SUMMARY OF IDENTITY ELEMENTS (1:72, 2:71, 3:70, 51:63 EF-1a TUNING) ===")
    for (grp, ac), gdf in df.groupby(["group", "anticodon"]):
        p1 = Counter(gdf["p1_72"]).most_common(4)
        p51 = Counter(gdf["p51_63"]).most_common(4)
        d73 = Counter(gdf["disc73"]).most_common(4)
        print(f"  {grp:14s} | {ac} (n={len(gdf):2d}) | 1:72={p1} | 51:63={p51} | 73={d73}", flush=True)

    # 3. Build anticodon-masked ML phylogeny of ALL clade + control Gln/Glu tRNAs (IQ-TREE 3 + AU test!)
    aln_in = TRNA_DIR / "trna_masked_ac.fna"
    aln_out = TRNA_DIR / "trna_masked_ac.aln.fna"
    tip_info = {}
    with open(aln_in, "w") as fout:
        for i, row in df.iterrows():
            tid = f"{row['group'][:4]}_{row['genome']}_{row['anticodon']}_{i}"
            tip_info[tid] = (row["group"], row["anticodon"])
            fout.write(f">{tid}\n{row['seq_masked_ac']}\n")
    r = subprocess.run(["mafft", "--quiet", "--maxiterate", "1000", "--localpair", str(aln_in)], capture_output=True, text=True, check=True)
    aln_out.write_text(r.stdout)

    # Unconstrained IQ-TREE 3 tree with ultrafast bootstrap
    uncon_pre = TRNA_DIR / "trna_unconstrained"
    subprocess.run([
        "iqtree3", "-s", str(aln_out), "-m", "GTR+F+G4", "-B", "1000",
        "-pre", str(uncon_pre), "-redo", "--quiet"
    ], check=True)

    # Build two competing topological constraints for AU test (resolving EV3!):
    # H1 (Gln-origin): clade tRNA(CUG) + clade tRNA(UUG) + archaeal tRNA-Gln(CUG/UUG) form a monophyletic clade vs all tRNA-Glu(CUC/UUC)
    # H2 (Glu-origin): clade tRNA(CUG) + clade/archaeal tRNA-Glu(CUC/UUC) form a monophyletic clade vs all tRNA-Gln(UUG/CUG)
    clade_cug = [t for t, (g, ac) in tip_info.items() if g == "clade" and ac == "CUG"]
    other_gln = [t for t, (g, ac) in tip_info.items() if (g == "clade" and ac == "UUG") or (g == "archaeal_ctrl" and ac in {"CUG", "UUG"})]
    all_glu = [t for t, (g, ac) in tip_info.items() if ac in {"CUC", "UUC"}]

    if clade_cug and other_gln and all_glu:
        c1_file = TRNA_DIR / "constraint_H1_GlnOrigin.nwk"
        c2_file = TRNA_DIR / "constraint_H2_GluOrigin.nwk"
        def fmt(lst):
            return lst[0] if len(lst) == 1 else f"({','.join(lst)})"
        c1_file.write_text(f"({fmt(clade_cug + other_gln)},{fmt(all_glu)});\n")
        c2_file.write_text(f"({fmt(clade_cug + all_glu)},{fmt(other_gln)});\n")

        h1_pre = TRNA_DIR / "trna_H1_Gln"
        h2_pre = TRNA_DIR / "trna_H2_Glu"
        subprocess.run(["iqtree3", "-s", str(aln_out), "-m", "GTR+F+G4", "-g", str(c1_file), "-pre", str(h1_pre), "-redo", "--quiet"], check=True)
        subprocess.run(["iqtree3", "-s", str(aln_out), "-m", "GTR+F+G4", "-g", str(c2_file), "-pre", str(h2_pre), "-redo", "--quiet"], check=True)

        trees_file = TRNA_DIR / "candidate_trees.nwk"
        trees_file.write_text(
            uncon_pre.with_suffix(".treefile").read_text().strip() + "\n" +
            h1_pre.with_suffix(".treefile").read_text().strip() + "\n" +
            h2_pre.with_suffix(".treefile").read_text().strip() + "\n"
        )
        au_pre = TRNA_DIR / "trna_AU_test"
        subprocess.run([
            "iqtree3", "-s", str(aln_out), "-m", "GTR+F+G4", "-z", str(trees_file),
            "-zb", "10000", "-au", "-n", "0", "-pre", str(au_pre), "-redo", "--quiet"
        ], check=True)

        print("\n=== IQ-TREE 3 AU TOPOLOGY TEST: ORIGIN OF CLADE tRNA(CUG) (ANTICODON 34-36 MASKED) ===", flush=True)
        iq_txt = au_pre.with_suffix(".iqtree").read_text()
        capture = False
        for line in iq_txt.splitlines():
            if "USER TREES" in line or "Tree      logL" in line:
                capture = True
            if capture:
                print(" ", line, flush=True)
                if line.startswith("p-AU"):
                    break

    # 4. Run GatD, GatE, and GluRS structural active-site audit
    audit_gatde_and_glurs()

if __name__ == "__main__":
    main()
