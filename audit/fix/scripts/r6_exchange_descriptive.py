#!/usr/bin/env python3
"""R6 (+F3 option b). Real code and output for the clade-internal codon co-alignment, replacing the missing generator of
results/03b_pairwise_exchange_summary.json and the hand-typed O/E values in scripts/05_finalize_199.py.

What this script does
  * Rebuilds every pair count in 03b from the saved ortholog alignments (results/ortholog_alns/og_*.aln.faa) by
    back-translating each aligned ORF (ORF extraction imported unchanged from scripts/03) and verifies them against the
    original 03b JSON (they match exactly).
  * Resamples the 66 ortholog families (gene-level bootstrap, B=10,000) for two contrasts.
  * Quantifies how divergent the compared sequences are (identity to AP040136 over aligned columns, terminal branch lengths,
    support of the single internal branch, number of families present in all four sequences), so that the numbers are not
    over-read as mutation counts.
  * Reads the existing Fitch-parsimony null result (scripts/03 output) instead of leaving it unreported.
It does NOT compute observed/expected ratios or any '1-step vs 2-step' statistic: at 30-35% protein identity aligned codons
are separated by many substitutions, so the pair frequencies mostly reflect amino-acid meaning x codon usage.
"""
import importlib.util
import json
from collections import Counter
from pathlib import Path

import numpy as np
from Bio import Phylo, SeqIO
from scipy import stats

B = Path(__file__).resolve().parents[3]
R = B / "audit/fix/results"
rng = np.random.default_rng(199)
NBOOT = 10000
sp = importlib.util.spec_from_file_location("s03", B / "scripts/03_intraclade_substitution_test.py")
s03 = importlib.util.module_from_spec(sp)
sp.loader.exec_module(s03)

by_mask = {}
for f in sorted((B / "data/clade").glob("*.fna")):
    for _, (nt, am, _) in s03.extract_orfs(f).items():
        by_mask[(f.stem, am)] = nt

per_og, og_names = [], []
ident = {}   # genome -> [identical, aligned] vs AP040136 over columns where both are unmasked residues
n_in_all4 = 0
for aln in sorted((B / "results/ortholog_alns").glob("og_*.aln.faa")):
    al = {r.id: str(r.seq) for r in SeqIO.parse(aln, "fasta")}
    cod = {}
    for g, a in al.items():
        nt = by_mask[(g, a.replace("-", ""))]
        ci, cl = 0, []
        for ch in a:
            if ch == "-":
                cl.append("---")
            else:
                cl.append(nt[3 * ci:3 * ci + 3])
                ci += 1
        cod[g] = cl
    if len(al) == 4:
        n_in_all4 += 1
    if "AP040136" in al:
        ref = al["AP040136"]
        for g, a in al.items():
            if g == "AP040136":
                continue
            ok = [(x, y) for x, y in zip(ref, a) if x not in "-X" and y not in "-X"]
            c = ident.setdefault(g, [0, 0])
            c[0] += sum(x == y for x, y in ok)
            c[1] += len(ok)
    ct = Counter()
    for col in range(len(next(iter(al.values())))):
        vals = [c[col] for c in cod.values() if len(c[col]) == 3 and set(c[col]) <= set("ACGT")]
        for i in range(len(vals)):
            for j in range(i + 1, len(vals)):
                if vals[i] != vals[j]:
                    ct[tuple(sorted((vals[i], vals[j])))] += 1
    per_og.append(ct)
    og_names.append(aln.name.split(".")[0])

tot = Counter()
for c in per_og:
    tot.update(c)
involve = lambda t, x: sum(v for k, v in t.items() if x in k)


def summ(t):
    cag, caa, gag, gaa = (involve(t, x) for x in ("CAG", "CAA", "GAG", "GAA"))
    q, e = t[("CAA", "CAG")], t[("GAA", "GAG")]
    cagE = t[("CAG", "GAG")] + t[("CAG", "GAA")]
    caaE = t[("CAA", "GAA")] + t[("CAA", "GAG")]
    return dict(CAG_total=cag, CAA_total=caa, GAG_total=gag, GAA_total=gaa,
                CAG_CAA=q, GAG_GAA=e, CAG_to_Glu=cagE, CAA_to_Glu=caaE,
                frac_CAG_exchanges_to_CAA=q / cag, frac_GAG_exchanges_to_GAA=e / gag,
                frac_CAG_exchanges_to_Glu=cagE / cag, frac_CAA_exchanges_to_Glu=caaE / caa,
                OR_CAGCAA_vs_GAGGAA=((q + .5) / (cag - q + .5)) / ((e + .5) / (gag - e + .5)),
                OR_CAGGlu_vs_CAAGlu=((cagE + .5) / (cag - cagE + .5)) / ((caaE + .5) / (caa - caaE + .5)))


pt = summ(tot)
# --- check against the original 03b JSON
ref = json.loads((B / "results/03b_pairwise_exchange_summary.json").read_text())
chk = {k: (tot[tuple(sorted(pr))], ref[k]) for k, pr in
       [("CAG_GAG", ("CAG", "GAG")), ("CAG_GAA", ("CAG", "GAA")), ("CAA_GAA", ("CAA", "GAA")), ("CAA_GAG", ("CAA", "GAG")),
        ("CAG_CAA", ("CAA", "CAG")), ("GAG_GAA", ("GAA", "GAG"))]}
assert all(a == b for a, b in chk.values()), chk
print("pair counts rebuilt from alignments match results/03b JSON:", chk)

# --- gene (ortholog family) bootstrap
keys = ["frac_CAG_exchanges_to_CAA", "frac_GAG_exchanges_to_GAA", "frac_CAG_exchanges_to_Glu", "frac_CAA_exchanges_to_Glu",
        "OR_CAGCAA_vs_GAGGAA", "OR_CAGGlu_vs_CAAGlu"]
boots = {k: [] for k in keys}
n = len(per_og)
for _ in range(NBOOT):
    t = Counter()
    for i in rng.integers(0, n, n):
        t.update(per_og[i])
    s = summ(t)
    for k in keys:
        boots[k].append(s[k])
ci = {k: [float(np.percentile(v, 2.5)), float(np.percentile(v, 97.5))] for k, v in boots.items()}
p_naive_a = stats.fisher_exact([[pt["CAG_CAA"], pt["CAG_total"] - pt["CAG_CAA"]], [pt["GAG_GAA"], pt["GAG_total"] - pt["GAG_GAA"]]])[1]
p_naive_b = stats.fisher_exact([[pt["CAG_to_Glu"], pt["CAG_total"] - pt["CAG_to_Glu"]], [pt["CAA_to_Glu"], pt["CAA_total"] - pt["CAA_to_Glu"]]])[1]
print("point estimates:", {k: round(pt[k], 4) for k in keys})
print("gene-bootstrap 95% CI:", {k: [round(x, 4) for x in v] for k, v in ci.items()})

# --- concentration across families
ncag_glu = sum(1 for c in per_og if c[("CAG", "GAA")] + c[("CAG", "GAG")] > 0)
ncag_caa = sum(1 for c in per_og if c[("CAA", "CAG")] > 0)
# --- partner ranks (corrects the 'exact rank order' statement)
def partners(x):
    c = Counter()
    for k, v in tot.items():
        if x in k:
            c[k[0] if k[1] == x else k[1]] += v
    return c.most_common(8)
# --- divergence
tree = Phylo.read(str(B / "results/ortholog_alns/clade_species.treefile"), "newick")
term = {t.name: t.branch_length for t in tree.get_terminals()}
internal = [(c.confidence, c.branch_length) for c in tree.get_nonterminals() if c.confidence is not None]
fitch = json.loads((B / "results/03_intraclade_summary.json").read_text())
out = dict(
    n_families=n, n_families_in_all_4_sequences=n_in_all4,
    pair_counts_rebuilt_equal_to_03b=True, pair_counts={f"{a}_{b}": tot[(a, b)] for a, b in
                                                          [("CAG", "GAG"), ("CAG", "GAA"), ("CAA", "GAA"), ("CAA", "GAG"), ("CAA", "CAG"), ("GAA", "GAG")]},
    totals=dict(CAG=pt["CAG_total"], CAA=pt["CAA_total"], GAG=pt["GAG_total"], GAA=pt["GAA_total"]),
    point=pt, gene_bootstrap_ci95=ci, naive_pair_level_fisher_p_not_valid=dict(CAGCAA_vs_GAGGAA=p_naive_a, CAGGlu_vs_CAAGlu=p_naive_b),
    share_bootstrap_OR_CAGCAA_vs_GAGGAA_ge_1=float(np.mean(np.array(boots["OR_CAGCAA_vs_GAGGAA"]) >= 1)),
    share_bootstrap_OR_CAGGlu_vs_CAAGlu_le_1=float(np.mean(np.array(boots["OR_CAGGlu_vs_CAAGlu"]) <= 1)),
    n_families_with_CAG_Glu_pair=ncag_glu, n_families_with_CAG_CAA_pair=ncag_caa,
    CAG_partners_top8=partners("CAG"), GAG_partners_top8=partners("GAG"), CAA_partners_top8=partners("CAA"),
    identity_to_AP040136_over_aligned_unmasked_columns={g: dict(identical=v[0], aligned=v[1], pct=100 * v[0] / v[1]) for g, v in ident.items()},
    terminal_branch_lengths_subst_per_site=term, internal_branch_support_and_length=internal,
    fitch_parsimony_null={k: fitch[k] for k in fitch if k.startswith("Test")},
)
(R / "r6_exchange_descriptive.json").write_text(json.dumps(out, indent=2, default=float))
with open(R / "r6_exchange_per_family.tsv", "w") as f:
    f.write("family\tCAG_GAA\tCAG_GAG\tCAA_CAG\tGAA_GAG\tCAA_GAA\tCAA_GAG\n")
    for nme, c in zip(og_names, per_og):
        f.write(f"{nme}\t{c[('CAG','GAA')]}\t{c[('CAG','GAG')]}\t{c[('CAA','CAG')]}\t{c[('GAA','GAG')]}\t{c[('CAA','GAA')]}\t{c[('CAA','GAG')]}\n")
print(json.dumps({k: out[k] for k in ["n_families_in_all_4_sequences", "identity_to_AP040136_over_aligned_unmasked_columns",
                                       "terminal_branch_lengths_subst_per_site", "internal_branch_support_and_length",
                                       "CAG_partners_top8", "GAG_partners_top8", "n_families_with_CAG_Glu_pair"]}, indent=1, default=float))
print("fitch null:", {k: (v["cag_caa"] if "cag_caa" in v else None, round(v["p"], 3)) for k, v in out["fitch_parsimony_null"].items()})
