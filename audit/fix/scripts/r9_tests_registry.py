#!/usr/bin/env python3
"""R9: registry of every statistical test or interval reported in REPORT_REVISED.md, counted from the result files, with the family
each belongs to and a within-family Bonferroni figure (largest p x number of tests in the family, capped at 1).
Output: audit/fix/results/tests_registry.tsv and tests_registry.json (counts used in the report's multiplicity section)."""
import json
import re
from pathlib import Path

import pandas as pd

B = Path(__file__).resolve().parents[3]
R = B / "audit/fix/results"
core = json.loads((R / "r2_core_tests.json").read_text())
sub = pd.read_csv(R / "r8_subset_core_tests.tsv", sep="\t")
anti = pd.read_csv(R / "r2_antidrift.tsv", sep="\t")
r8 = json.loads((R / "r8_summary.json").read_text())
apsens = pd.read_csv(R / "r8_ap040136_orf_sensitivity.tsv", sep="\t")
rtests = pd.read_csv(R / "r8_residue_tests.tsv", sep="\t")
adg = pd.read_csv(R / "r8_antidrift_per_genome.tsv", sep="\t")
ex = json.loads((R / "r6_exchange_descriptive.json").read_text())
g3 = json.loads((R / "r7_gc3_drift_summary.json").read_text())
g3t = pd.read_csv(R / "r7_gc3_drift_table.tsv", sep="\t")
cgr = pd.read_csv(R / "r2_control_groups.tsv", sep="\t")
pf = pd.read_csv(R / "r5/r5_pfam_summary_by_query.tsv", sep="\t")
TIERS = ["T80", "T90", "T100"]
rows = []


def add(fid, analysis, role, ps, note="", n=None):
    ps = [p for p in ps if p is not None]
    n = len(ps) if n is None else n
    rows.append(dict(family=fid, analysis=analysis, role=role, n_tests=n,
                     smallest_p=min(ps) if ps else None, largest_p=max(ps) if ps else None,
                     largest_p_x_n=min(1.0, max(ps) * n) if ps else None, note=note))


add("F1", "Core claim, 4 clade sequences: pooled Fisher, ortholog-collapsed Fisher, gene-stratified exact; 3 thresholds", "confirmatory (pooled four sequences; the primary test is F2, AP040136 alone at T80)",
    [core[t][k]["p"] if k != "pooled" else core[t]["pooled_p"] for t in TIERS for k in ["pooled", "collapsed", "stratified"]],
    "thresholds are sensitivity analyses of one hypothesis")
add("F2", "Core claim, AP040136 alone and 3 contigs alone: gene-stratified exact; 3 thresholds x 2 sets", "confirmatory (primary test: AP040136 alone, gene-stratified exact at T80)", list(sub.stratified_p_one_sided))
add("F2b", "Same subsets, pooled Fisher (two-sided)", "supporting", list(sub.pooled_p_two_sided))
add("F3", "Core claim per clade sequence (Fisher): 4 sequences x 3 thresholds", "descriptive (some sequences carry <=2 CAG sites)",
    [core[t]["per_genome"][g]["fisher_p"] for t in TIERS for g in core[t]["per_genome"]])
add("F4", "Leave-one-sequence-out (Fisher): 4 x 3 thresholds", "robustness", [core[t]["leave_one_genome_out"][g]["fisher_p"] for t in TIERS for g in core[t]["leave_one_genome_out"]])
cl = anti[anti.group == "clade"]
add("F5", "Anti-drift depletion, clade: per-site Poisson-binomial and ortholog-collapsed; 3 thresholds", "confirmatory (the same CAG-at-Gln observation as F1/F2 against an a priori expectation; not independent evidence)",
    list(cl.p_obs_or_fewer) + [v["p_obs_or_fewer"] for v in r8["antidrift_collapsed"].values()])
add("F5b", "Anti-drift per genome, 24 genomes x 3 thresholds (calibration)", "descriptive calibration", list(adg.p_obs_or_fewer.dropna()))
fires = sum(int(g3t[f"{t}_fires_p<0.01"].sum()) for t in TIERS)
add("F6", "Drift-ratio per-genome tests (p<0.01), 20 control genomes x 3 thresholds", "descriptive (original test, rerun)", [], n=len(g3t) * len(TIERS),
    note=f"{fires} fire at p<0.01 in total")
ncor = 0
for t in TIERS:
    for sname, d in g3[t].items():
        ncor += sum(1 for k in d if k.startswith("spearman") or k.startswith("mannwhitney"))
ncor += 2  # R8: GC vs CAG Glu share, T80 and T100
add("F7", "Exploratory associations (GC3 or GC or CAG share vs drift ratio / CAG Glu share), all subsets and thresholds", "exploratory, uncorrected", [], n=ncor)
add("F8", "Fitch parsimony tests on the 4-sequence tree (one-sided and two-sided p reported for the same 5 tests)", "descriptive, low power", [v["p"] for v in ex["fitch_parsimony_null"].values()])
_pau = {}
for _ln in (B / "results/trna_gatde/trna_AU_test.iqtree").read_text().splitlines():
    _t = [x for x in _ln.split() if x not in ("+", "-")]
    if len(_t) == 8 and _t[0] in ("1", "2", "3") and _t[1].lstrip("-").replace(".", "", 1).isdigit():
        _pau[_t[0]] = float(_t[-1])
add("F9", "AU topology tests (tRNA origin), 2 constrained trees", "descriptive", [_pau["2"], _pau["3"]], note="p-AU values read from the original trna_AU_test.iqtree")
add("F10", "Glu-share intervals: control groups (7 groups x 2 thresholds x 2 codons) and AP040136 alone (2 thresholds x 2 codons)", "descriptive intervals, no test", [], n=len(cgr) + 4)
add("F11", "Exchange fractions / odds ratios with gene bootstrap intervals (6), and the pair-level Fisher p-value shown only to be marked invalid (1)", "descriptive intervals, no valid test", [], n=7)
add("F12", "Pfam domain decisions against gathering thresholds (clade GatD/GatE queries)", "threshold decisions, no p-value test", [], n=int((pf.kind == "clade").sum()))
add("F2c", "AP040136 alone, ORF-level sensitivity: leave-one-ORF-out fits, every removal of 3 informative ORFs, neighbouring-site collapse (per tier)", "robustness of F2 (smallest and largest p are over the 9 per-tier summary values: worst leave-one-out, worst three-ORF removal, neighbour collapse; the other fits are counted but not listed)",
    list(apsens.loo_worst_p) + list(apsens.worst3_p) + list(apsens.runcollapse_p), n=int(apsens.n_loo_fits.sum() + apsens.n_triples.sum()) + len(apsens),
    note="largest p = worst case over all variants; each fit is counted")
add("F5c", "Anti-drift, control groups (endosymbionts, archaea, bacteria) x 3 thresholds, as printed in the report table", "descriptive calibration",
    list(anti[anti.group != "clade"].p_obs_or_fewer))
add("F16", "AP040136 alone under the page's own DIAMOND criterion (>=10 reference homologs, >=80% agreement): pooled Fisher", "supporting", [r8["ap_page_criterion"]["fisher_p_two_sided"]])
add("F13", "Residue-level Fisher tests, CAG vs CAA sites (every residue incl. E and Q, T80 and T100) and 2 non-E/Q-share tests", "exploratory, uncorrected",
    [], n=len(rtests) + 2, note="the report quotes the 17 non-E/Q comparisons at T80 and corrects the one nominal hit for them")
add("F14", "Gene-bootstrap odds-ratio intervals for the core tests (F1 3 tiers, F2 6 subset analyses)", "descriptive intervals, no test", [], n=9)
add("F15", "Pooled drift-ratio Fisher tests over the 14 labelled controls (3 thresholds)", "descriptive (original test, rerun)", [], n=3)
T = pd.DataFrame(rows)
T = T.iloc[sorted(range(len(T)), key=lambda i: (int(re.match(r"F(\d+)", T.family.iloc[i]).group(1)), T.family.iloc[i]))].reset_index(drop=True)
T.to_csv(R / "tests_registry.tsv", sep="\t", index=False)
tot = int(T.n_tests.sum())
conf = int(T[T.family.isin(["F1", "F2", "F5"])].n_tests.sum())
out = dict(n_total=tot, n_confirmatory=conf, n_families=len(T), n_exploratory=ncor,
           bonf_F1=float(T[T.family == "F1"].largest_p_x_n.iloc[0]), bonf_F2=float(T[T.family == "F2"].largest_p_x_n.iloc[0]),
           bonf_F5=float(T[T.family == "F5"].largest_p_x_n.iloc[0]), bonf_conf_all=float(max(T[T.family.isin(["F1", "F2", "F5"])].largest_p) * conf))
(R / "tests_registry.json").write_text(json.dumps(out, indent=2))
print(T.to_string(index=False, float_format=lambda x: f"{x:.3g}"))
print(out)
