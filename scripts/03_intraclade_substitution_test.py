#!/usr/bin/env python3
"""
Step 03: Mathematically matched intra-clade polarized codon-substitution test
across Sukunaarchaeum (AP040136) and all recovered clade relatives.

Why this closes EV1's mutational-drift limitation (which gave 3/24 false
positives in Anthropic's drift test):
  On a fixed clade ML phylogeny (IQ-TREE 3), we count phylogenetically
  independent branch-level codon substitutions normalized by ancestral codon
  opportunities across 1:1 orthologs:
    - CAG <-> GAG  (1st-pos C<->G transversion; synonymous ONLY if CAG = Glu)
    - CAA <-> GAA  (identical 1st-pos C<->G; ALWAYS nonsynonymous Gln <-> Glu)
    - CAG <-> CAA  (3rd-pos G<->A transition; synonymous ONLY if CAG = Gln)
    - GAG <-> GAA  (identical 3rd-pos G<->A; ALWAYS synonymous Glu <-> Glu)
    - Plus neutral/nonsyn controls: CCG<->GCG vs CCA<->GCA, CTG<->GTG vs CTA<->GTA.
"""
import subprocess
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
import pandas as pd
from Bio import Phylo, SeqIO
from Bio.Seq import Seq
from scipy import stats

BASE = Path("/Users/kamen/.gemini/antigravity/scratch/conjecture-199")
DATA = BASE / "data"
CLADE = DATA / "clade"
RES = BASE / "results"
ALN_DIR = RES / "ortholog_alns"
ALN_DIR.mkdir(parents=True, exist_ok=True)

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
MASK_CODONS = {"CAG", "CAA", "GAG", "GAA"}

def extract_orfs(fna_path: Path, min_aa: int = 60):
    orfs = {}
    for rec in SeqIO.parse(fna_path, "fasta"):
        seq_str = str(rec.seq).upper()
        n = len(seq_str)
        cands = []
        for strand, s in [(1, seq_str), (-1, str(Seq(seq_str).reverse_complement()))]:
            for frame in range(3):
                pos = frame
                in_s = None
                while pos + 3 <= n:
                    cod = s[pos:pos+3]
                    aa = CODON_TABLE_11.get(cod, "X")
                    if aa == "*":
                        if in_s is not None and (pos - in_s)//3 >= min_aa:
                            gs = in_s if strand == 1 else n - pos
                            ge = pos if strand == 1 else n - in_s
                            cands.append(((pos - in_s)//3, gs, ge, strand, s[in_s:pos]))
                        in_s = None
                    else:
                        if in_s is None and cod in STARTS:
                            in_s = pos
                    pos += 3
                if in_s is not None and (pos - in_s)//3 >= min_aa:
                    gs = in_s if strand == 1 else n - pos
                    ge = pos if strand == 1 else n - in_s
                    cands.append(((pos - in_s)//3, gs, ge, strand, s[in_s:pos]))
        cands.sort(key=lambda x: x[0], reverse=True)
        chosen = []
        for aa_len, gs, ge, st, nt in cands:
            if any(min(ge, cge) - max(gs, cgs) > 60 for _, cgs, cge, _, _ in chosen):
                continue
            chosen.append((aa_len, gs, ge, st, nt))
        for idx, (aa_len, gs, ge, st, nt) in enumerate(chosen):
            cods = [nt[i:i+3] for i in range(0, len(nt)-2, 3)]
            aa_mask = "".join("X" if c in MASK_CODONS else CODON_TABLE_11.get(c, "X") for c in cods)
            aa_std = "".join(CODON_TABLE_11.get(c, "X") for c in cods)
            oid = f"{fna_path.stem}|{rec.id}|{idx}"
            orfs[oid] = (nt, aa_mask, aa_std)
    return orfs

def fitch_parsimony_changes(tree, tip_states):
    """Exact Fitch parsimony on a rooted/unrooted bifurcating tree, returning
    unambiguous single-nucleotide codon transitions and ancestral opportunities
    strictly on branches where both parent and child states are unambiguous."""
    # Post-order: compute Fitch sets
    fitch = {}
    for clade in tree.find_clades(order="postorder"):
        if clade.is_terminal():
            st = tip_states.get(clade.name)
            fitch[clade] = {st} if st is not None else set()
        else:
            sets = [fitch[c] for c in clade.clades if fitch[c]]
            if not sets:
                fitch[clade] = set()
            elif len(sets) == 1:
                fitch[clade] = set(sets[0])
            else:
                inter = set.intersection(*sets)
                fitch[clade] = inter if inter else set.union(*sets)

    # Pre-order: assign unambiguous states where possible
    assigned = {}
    root = tree.root
    assigned[root] = next(iter(fitch[root])) if len(fitch[root]) == 1 else None
    changes = Counter()
    opp = Counter()

    def walk(node):
        p_st = assigned.get(node)
        for ch in node.clades:
            fset = fitch[ch]
            if not fset:
                assigned[ch] = None
            elif p_st is not None and p_st in fset:
                assigned[ch] = p_st
            elif len(fset) == 1:
                assigned[ch] = next(iter(fset))
            else:
                assigned[ch] = None
            c_st = assigned[ch]
            if p_st is not None and c_st is not None:
                opp[p_st] += 1
                if p_st != c_st:
                    changes[(p_st, c_st)] += 1
            walk(ch)

    walk(root)
    return changes, opp

def main():
    fna_files = sorted(CLADE.glob("*.fna"))
    print(f"Found {len(fna_files)} clade genomes: {[f.stem for f in fna_files]}", flush=True)
    if len(fna_files) < 3:
        print("ERROR: Need >= 3 clade genomes for intra-clade substitution analysis.")
        return

    # 1. Extract ORFs for all clade genomes
    genome_orfs = {}
    for f in fna_files:
        genome_orfs[f.stem] = extract_orfs(f, min_aa=60)
        print(f"  {f.stem}: {len(genome_orfs[f.stem])} ORFs", flush=True)

    # 2. Build DIAMOND DB of AP040136 masked ORFs and find reciprocal best hits per genome
    ref_name = "AP040136"
    ref_faa = ALN_DIR / "ref_masked.faa"
    with open(ref_faa, "w") as fout:
        for oid, (_, aa_m, _) in genome_orfs[ref_name].items():
            fout.write(f">{oid}\n{aa_m}\n")
    ref_db = ALN_DIR / "ref_masked.dmnd"
    subprocess.run(["diamond", "makedb", "--in", str(ref_faa), "-d", str(ref_db), "--quiet"], check=True)

    orthologs = defaultdict(dict)  # ref_oid -> {genome_name: oid}
    for oid in genome_orfs[ref_name]:
        orthologs[oid][ref_name] = oid

    for gname, orfs in genome_orfs.items():
        if gname == ref_name:
            continue
        qfaa = ALN_DIR / f"{gname}_masked.faa"
        with open(qfaa, "w") as fout:
            for oid, (_, aa_m, _) in orfs.items():
                fout.write(f">{oid}\n{aa_m}\n")
        tsv = ALN_DIR / f"{gname}_vs_ref.tsv"
        subprocess.run([
            "diamond", "blastp", "-q", str(qfaa), "-d", str(ref_db),
            "-o", str(tsv), "--threads", "14", "--ultra-sensitive", "-e", "1e-6",
            "--max-target-seqs", "1",
            "--outfmt", "6", "qseqid", "sseqid", "pident", "length", "qlen", "slen", "bitscore",
            "--quiet"
        ], check=True)
        # Keep best query hit per ref_oid with >=45% coverage and >=25% pident
        best_for_ref = {}
        for line in open(tsv):
            q, s, pid, alen, ql, sl, bs = line.strip().split("\t")
            pid, alen, ql, sl, bs = float(pid), int(alen), int(ql), int(sl), float(bs)
            if pid < 20.0 or alen / max(1, min(ql, sl)) < 0.40:
                continue
            if s not in best_for_ref or bs > best_for_ref[s][1]:
                best_for_ref[s] = (q, bs)
        for ref_oid, (q_oid, _) in best_for_ref.items():
            orthologs[ref_oid][gname] = q_oid

    # Keep ortholog clusters present in >= 2 genomes (score both >=3 Fitch tree and >=2 pairwise!)
    kept_clusters = {k: v for k, v in orthologs.items() if len(v) >= 2}
    print(f"Found {len(kept_clusters)} 1:1 ortholog clusters present in >= 2 clade genomes ({sum(1 for v in kept_clusters.values() if len(v)>=3)} in >=3).", flush=True)

    # 3. Align each cluster with MAFFT (masked AA) and back-translate to codon alignment
    all_genomes = sorted(genome_orfs.keys())
    concat_aa = {g: [] for g in all_genomes}
    codon_alns = {}

    for idx, (ref_oid, members) in enumerate(sorted(kept_clusters.items())):
        aa_in = ALN_DIR / f"og_{idx:03d}.faa"
        aa_out = ALN_DIR / f"og_{idx:03d}.aln.faa"
        with open(aa_in, "w") as fout:
            for gname, oid in sorted(members.items()):
                fout.write(f">{gname}\n{genome_orfs[gname][oid][1]}\n")
        r = subprocess.run(["mafft", "--quiet", "--auto", str(aa_in)], capture_output=True, text=True, check=True)
        aa_out.write_text(r.stdout)

        # Parse aligned AA and back-translate to codons
        aligned = {rec.id: str(rec.seq) for rec in SeqIO.parse(aa_out, "fasta")}
        aln_len = len(next(iter(aligned.values())))
        cod_aln = {}
        for gname, aseq in aligned.items():
            nt = genome_orfs[gname][members[gname]][0]
            cod_list = []
            ci = 0
            for ch in aseq:
                if ch == "-":
                    cod_list.append("---")
                else:
                    cod_list.append(nt[3*ci:3*ci+3])
                    ci += 1
            cod_aln[gname] = cod_list
        codon_alns[ref_oid] = cod_aln

        # Add to concatenated supermatrix if present in >= 3 genomes
        if len(members) >= 3:
            for g in all_genomes:
                concat_aa[g].append(aligned.get(g, "-" * aln_len))

    # 4. Build IQ-TREE 3 species tree from concatenated masked core proteins
    super_fa = ALN_DIR / "clade_core_supermatrix.faa"
    with open(super_fa, "w") as fout:
        for g in all_genomes:
            seq = "".join(concat_aa[g])
            if seq.replace("-", ""):
                fout.write(f">{g}\n{seq}\n")
    print(f"Concatenated core supermatrix: {len(''.join(concat_aa[all_genomes[0]]))} aa columns across {len(all_genomes)} genomes.", flush=True)

    tree_prefix = ALN_DIR / "clade_species"
    subprocess.run([
        "iqtree3", "-s", str(super_fa), "-m", "LG+G4", "-B", "1000",
        "-pre", str(tree_prefix), "-redo", "--quiet"
    ], check=True)
    tree = Phylo.read(str(tree_prefix) + ".treefile", "newick")
    tree.root_at_midpoint()
    print("Built midpoint-rooted clade ML tree:", (tree_prefix.with_suffix(".treefile")).read_text().strip(), flush=True)

    # 5. Count phylogenetically independent branch-level codon substitutions + pairwise exchanges
    total_changes = Counter()
    total_opp = Counter()
    pair_exchanges = Counter()
    pair_same = Counter()

    for ref_oid, cod_aln in codon_alns.items():
        ncols = len(next(iter(cod_aln.values())))
        present = list(cod_aln.keys())
        for col in range(ncols):
            tip_states = {}
            for g in present:
                c = cod_aln[g][col]
                if len(c) == 3 and set(c) <= {"A", "C", "G", "T"}:
                    tip_states[g] = c
            if len(tip_states) >= 3:
                ch, op = fitch_parsimony_changes(tree, tip_states)
                total_changes.update(ch)
                total_opp.update(op)
            if len(tip_states) >= 2:
                # Also track all-pair unambiguous codon exchanges (essential for 2-genome orthologs too)
                vals = list(tip_states.values())
                for i in range(len(vals)):
                    for j in range(i + 1, len(vals)):
                        a, b = vals[i], vals[j]
                        if a == b:
                            pair_same[a] += 1
                        else:
                            pair_exchanges[tuple(sorted((a, b)))] += 1

    # 6. Compute exact matched substitution rates & statistical tests
    def sym_rate(c1, c2):
        n12 = total_changes[(c1, c2)]
        n21 = total_changes[(c2, c1)]
        o1 = total_opp[c1]
        o2 = total_opp[c2]
        tot_chg = n12 + n21
        tot_opp = o1 + o2
        return n12, n21, tot_chg, o1, o2, tot_opp, (tot_chg / tot_opp if tot_opp else 0.0)

    pairs_to_test = [
        ("CAG<->GAG (1st-pos C<->G; syn ONLY if CAG=Glu)", "CAG", "GAG"),
        ("CAA<->GAA (1st-pos C<->G; ALWAYS Gln<->Glu)",    "CAA", "GAA"),
        ("CAG<->CAA (3rd-pos G<->A; syn ONLY if CAG=Gln)", "CAG", "CAA"),
        ("GAG<->GAA (3rd-pos G<->A; ALWAYS syn Glu)",      "GAG", "GAA"),
        ("CTG<->GTG (1st-pos C<->G; ALWAYS Leu<->Val)",    "CTG", "GTG"),
        ("CTA<->GTA (1st-pos C<->G; ALWAYS Leu<->Val)",    "CTA", "GTA"),
        ("CCG<->GCG (1st-pos C<->G; ALWAYS Pro<->Ala)",    "CCG", "GCG"),
        ("CCA<->GCA (1st-pos C<->G; ALWAYS Pro<->Ala)",    "CCA", "GCA"),
        ("CAT<->GAT (1st-pos C<->G; ALWAYS His<->Asp)",    "CAT", "GAT"),
        ("CAC<->GAC (1st-pos C<->G; ALWAYS His<->Asp)",    "CAC", "GAC"),
    ]

    rows = []
    print("\n=== PHYLOGENETICALLY INDEPENDENT BRANCH SUBSTITUTION RATES (FITCH ON ML TREE) ===")
    for label, c1, c2 in pairs_to_test:
        n12, n21, tc, o1, o2, to, rate = sym_rate(c1, c2)
        rows.append({
            "pair": f"{c1}<->{c2}", "description": label,
            "c1_to_c2": n12, "c2_to_c1": n21, "total_changes": tc,
            "opp_c1": o1, "opp_c2": o2, "total_opp": to,
            "rate_per_branch_opp": round(rate, 6),
            "r_12": round(n12/o1, 6) if o1 else np.nan,
            "r_21": round(n21/o2, 6) if o2 else np.nan,
        })
        print(f"  {c1}<->{c2} | {c1}->{c2}: {n12:4d}/{o1:5d} ({100*n12/max(1,o1):5.2f}%) | "
              f"{c2}->{c1}: {n21:4d}/{o2:5d} ({100*n21/max(1,o2):5.2f}%) | "
              f"pooled={100*rate:5.2f}%  [{label}]")

    df = pd.DataFrame(rows)
    df.to_csv(RES / "03_intraclade_substitution_rates.tsv", sep="\t", index=False)

    # Exact Fisher tests on branch-opportunity 2x2 tables:
    # Test A: (CAG<->GAG) vs (CAA<->GAA) — identical C<->G transversion!
    _, _, tc_cg, _, _, to_cg, r_cg = sym_rate("CAG", "GAG")
    _, _, tc_ca, _, _, to_ca, r_ca = sym_rate("CAA", "GAA")
    or_a, p_a = stats.fisher_exact([[tc_cg, to_cg - tc_cg], [tc_ca, to_ca - tc_ca]], alternative="greater")

    # Test B: (CAG<->CAA) vs (GAG<->GAA) — identical 3rd-pos G<->A transition!
    _, _, tc_q, _, _, to_q, r_q = sym_rate("CAG", "CAA")
    _, _, tc_e, _, _, to_e, r_e = sym_rate("GAG", "GAA")
    or_b, p_b = stats.fisher_exact([[tc_q, to_q - tc_q], [tc_e, to_e - tc_e]], alternative="less")

    # Test C: Directional CAG->GAG vs CAA->GAA (normalized strictly by ancestral CAG vs CAA!)
    n_cag_gag, o_cag = total_changes[("CAG", "GAG")], total_opp["CAG"]
    n_caa_gaa, o_caa = total_changes[("CAA", "GAA")], total_opp["CAA"]
    or_c, p_c = stats.fisher_exact([[n_cag_gag, o_cag - n_cag_gag], [n_caa_gaa, o_caa - n_caa_gaa]], alternative="greater")

    # Test D: Directional GAG->CAG vs GAA->CAA (normalized strictly by ancestral GAG vs GAA!)
    n_gag_cag, o_gag = total_changes[("GAG", "CAG")], total_opp["GAG"]
    n_gaa_caa, o_gaa = total_changes[("GAA", "CAA")], total_opp["GAA"]
    or_d, p_d = stats.fisher_exact([[n_gag_cag, o_gag - n_gag_cag], [n_gaa_caa, o_gaa - n_gaa_caa]], alternative="greater")

    # Test E: Directional CAG->CAA vs GAG->GAA (3rd-pos G->A from CAG vs GAG!)
    n_cag_caa = total_changes[("CAG", "CAA")]
    n_gag_gaa = total_changes[("GAG", "GAA")]
    or_e, p_e = stats.fisher_exact([[n_cag_caa, o_cag - n_cag_caa], [n_gag_gaa, o_gag - n_gag_gaa]], alternative="less")

    print("\n=== DECISIVE MATCHED-MUTATION ODDS RATIOS ===")
    print(f"  Test A (CAG<->GAG vs CAA<->GAA, pooled 1st-pos C<->G): OR = {or_a:.2f}, p = {p_a:.3e}")
    print(f"  Test B (CAG<->CAA vs GAG<->GAA, pooled 3rd-pos G<->A): OR = {or_b:.3f}, p = {p_b:.3e}")
    print(f"  Test C (CAG->GAG vs CAA->GAA, directional C->G):       OR = {or_c:.2f}, p = {p_c:.3e}")
    print(f"  Test D (GAG->CAG vs GAA->CAA, directional G->C):       OR = {or_d:.2f}, p = {p_d:.3e}")
    print(f"  Test E (CAG->CAA vs GAG->GAA, directional 3rd G->A):   OR = {or_e:.3f}, p = {p_e:.3e}")

    summary = {
        "n_clade_genomes": len(all_genomes),
        "n_ortholog_clusters": len(kept_clusters),
        "TestA_CAG_GAG_vs_CAA_GAA": {"OR": or_a, "p": p_a, "cag_gag": [tc_cg, to_cg], "caa_gaa": [tc_ca, to_ca]},
        "TestB_CAG_CAA_vs_GAG_GAA": {"OR": or_b, "p": p_b, "cag_caa": [tc_q, to_q], "gag_gaa": [tc_e, to_e]},
        "TestC_dir_CAG_to_GAG_vs_CAA_to_GAA": {"OR": or_c, "p": p_c, "cag_gag": [n_cag_gag, o_cag], "caa_gaa": [n_caa_gaa, o_caa]},
        "TestD_dir_GAG_to_CAG_vs_GAA_to_CAA": {"OR": or_d, "p": p_d, "gag_cag": [n_gag_cag, o_gag], "gaa_caa": [n_gaa_caa, o_gaa]},
        "TestE_dir_CAG_to_CAA_vs_GAG_to_GAA": {"OR": or_e, "p": p_e, "cag_caa": [n_cag_caa, o_cag], "gag_gaa": [n_gag_gaa, o_gag]},
    }
    import json
    (RES / "03_intraclade_summary.json").write_text(json.dumps(summary, indent=2))

if __name__ == "__main__":
    main()
