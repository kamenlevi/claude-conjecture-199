#!/usr/bin/env python3
"""Builds the revised text from result files only. No data-derived number in the templates is typed by hand: every {{key}} is
filled from audit/fix/results/*, audit/fix/tables/*, results/04_gatde_glurs_audit.json (Antigravity's, unmodified) or
results/page_facts_199.json (what r10 read from the locally retained copy of the conjecture page). A missing key aborts the build. Also writes numbers_used.json (key -> value) for the check.

Writes: audit/fix/REPORT_REVISED.md, ANTHROPIC_FEEDBACK_REVISED.txt, FIX_LOG.md, numbers_used.json,
        audit/fix/tables/TableS1_codon_meaning_rerun.tsv, TableS3_core_tests.tsv
"""
import html
import json
import re
import sys
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd

B = Path(__file__).resolve().parents[3]
F = B / "audit/fix"
R = F / "results"
TP = F / "templates"
N = {}


def sci(p):
    if p == 0:
        return "<1e-300"
    if p >= 0.1:
        return f"{p:.2f}"
    if p >= 0.01:
        return f"{p:.3f}"
    if p >= 0.001:
        return f"{p:.4f}"
    return re.sub(r"e([+-])0*(\d)", r"e\1\2", f"{p:.1e}")


def pct(x, d=1):
    return f"{100 * x:.{d}f}%"


def md_table(header, rows):
    out = ["| " + " | ".join(header) + " |", "|" + "|".join(["---"] * len(header)) + "|"]
    out += ["| " + " | ".join(str(c) for c in r) + " |" for r in rows]
    return "\n".join(out)


def dist(series, total=None):
    c = Counter(series)
    tot = total or sum(c.values())
    return ", ".join(f"{k} {v}/{tot}" for k, v in c.most_common())


# ------------------------------------------------------------------ load
core = json.loads((R / "r2_core_tests.json").read_text())
anti = pd.read_csv(R / "r2_antidrift.tsv", sep="\t")
cgr = pd.read_csv(R / "r2_control_groups.tsv", sep="\t")
t1 = pd.read_csv(R / "r1_codon_meaning_all_genomes.tsv", sep="\t")
t1i = t1.set_index("genome")
gst = pd.read_csv(R / "r1_genome_stats.tsv", sep="\t").set_index("genome")
fid = pd.read_csv(R / "r1_fidelity_vs_original.tsv", sep="\t")
code = pd.read_csv(R / "r1_genetic_code_assignment.tsv", sep="\t")
orig = pd.read_csv(B / "results/02_codon_meaning_all_genomes.tsv", sep="\t").set_index("genome")
ann = pd.read_csv(F / "tables/control_annotation.tsv", sep="\t").set_index("genome")
ex = json.loads((R / "r6_exchange_descriptive.json").read_text())
g3 = json.loads((R / "r7_gc3_drift_summary.json").read_text())
g3t = pd.read_csv(R / "r7_gc3_drift_table.tsv", sep="\t").set_index("genome")
gatd_json = json.loads((B / "results/04_gatde_glurs_audit.json").read_text())
pf = pd.read_csv(R / "r5/r5_pfam_summary_by_query.tsv", sep="\t")
prof = pd.read_csv(R / "r5/r5_profile_search.tsv", sep="\t")
site5 = pd.read_csv(R / "r5/r5_gatd_active_site.tsv", sep="\t").set_index("METTH_pos")
trna = pd.read_csv(F / "tables/TableS2_trna_gln_glu_tRNAscanSE.tsv", sep="\t")
darm = json.loads((R / "r4b_darm.json").read_text())
recall = pd.read_csv(R / "r4_gff_recall.tsv", sep="\t")
pagem = json.loads((R / "r3b_page_membership.json").read_text())
PENDING = "--allow-pending" in sys.argv
_r3p = R / "r3/r3_membership_summary.json"
if not _r3p.exists() and not PENDING:
    raise SystemExit("R3 summary missing (tree not finished); use --allow-pending only for a dry run")
r3 = json.loads(_r3p.read_text()) if _r3p.exists() else None
CLADE = ["AP040136", "ERZ28654971", "ERZ21818090", "ERZ925373"]
LABEL = {"AP040136": "AP040136 (published genome)", "ERZ28654971": "ERZ28654971 contig (TARA scaffold_5)",
         "ERZ21818090": "ERZ21818090 contig (NODE_4)", "ERZ925373": "ERZ925373 contig (k127_89846)"}

# ------------------------------------------------------------------ numbers on the conjecture page (page_facts_199.json, written by r10 from the locally retained copy)
_pf_path = R / "page_facts_199.json"
if not _pf_path.exists():
    raise SystemExit("results/page_facts_199.json is missing. It is written by scripts/r10_page_facts.py from the locally retained copy of the conjecture page "
                     "(the copy itself is not redistributed); restore the file or regenerate it with the copy present.")
pagef = json.loads(_pf_path.read_text())
N.update(pagef["values"])
N["page_marker_support"] = pagem["page_marker_tree_claim"]
N["page_n_relatives"] = pagem["page_ten_relatives_text"]
N["page_listed_all_three"] = "yes" if all(pagem["ours_listed"].values()) else "no"

# ------------------------------------------------------------------ core tests
tiers = {"T80": "at least 3 homologs, at least 80% agreement", "T90": "at least 5 homologs, at least 90% agreement", "T100": "at least 5 homologs, 100% agreement"}
rows = []
for t, crit in tiers.items():
    c = core[t]
    for k in ["CAG_E", "CAG_Q", "CAA_E", "CAA_Q", "n_sites", "n_gene_clusters"]:
        N[f"{t}_{k}"] = c[k]
    N[f"{t}_OR"] = f"{c['pooled_OR']:.1f}"
    N[f"{t}_p_pooled"] = sci(c["pooled_p"])
    N[f"{t}_p_collapsed"] = sci(c["collapsed"]["p"])
    N[f"{t}_collapsed_CAG"] = f"{c['collapsed']['CAG_E']} E / {c['collapsed']['CAG_Q']} Q"
    N[f"{t}_collapsed_CAA"] = f"{c['collapsed']['CAA_E']} E / {c['collapsed']['CAA_Q']} Q"
    N[f"{t}_p_strat"] = sci(c["stratified"]["p"])
    N[f"{t}_ci"] = f"{c['bootstrap']['ci_lo']:.0f}-{c['bootstrap']['ci_hi']:.0f}"
    N[f"{t}_share_boot"] = f"{c['bootstrap']['share_OR_le_1']:.4f}"
    N[f"{t}_n_inf"] = c["stratified"]["n_informative_clusters"]
    N[f"{t}_boot_OR"] = f"{c['bootstrap']['OR']:.1f}"
    rows.append([t, crit, f"{c['CAG_E']} / {c['CAG_Q']}", f"{c['CAA_E']} / {c['CAA_Q']}", N[f"{t}_OR"], N[f"{t}_p_pooled"],
                 N[f"{t}_p_collapsed"], N[f"{t}_p_strat"], N[f"{t}_ci"], c["n_gene_clusters"]])
N["core_table"] = md_table(["Threshold", "Site rule", "CAG E / Q", "CAA E / Q", "OR (pooled)", "p, pooled sites (assumes independent sites)",
                            "p, ortholog-collapsed sites", "p, gene-stratified exact (one-sided)", "OR 95% CI, gene bootstrap", "gene clusters with sites"], rows)
c100 = core["T100"]
N["T100_E_share_of_EQ"] = pct(c100["CAG_E"] / (c100["CAG_E"] + c100["CAG_Q"]))
n_inv = int(t1i.loc[CLADE, "T100_CAG_tot"].sum())
N["T100_CAG_invariant_total"] = n_inv
N["T100_CAG_E_share_of_invariant"] = pct(c100["CAG_E"] / n_inv)
N["T100_CAG_other_residue"] = n_inv - c100["CAG_E"] - c100["CAG_Q"]
N["T80_CAA_E_share"] = pct(core["T80"]["CAA_E"] / (core["T80"]["CAA_E"] + core["T80"]["CAA_Q"]))
N["T100_CAA_E_share"] = pct(c100["CAA_E"] / (c100["CAA_E"] + c100["CAA_Q"]))
_m = re.search(r"2×2 Fisher `OR = [\d.]+`, `p = ([\d.]+) × 10\^\{-(\d+)\}", next(q for q in [B / "REPORT.md", B / "original_antigravity_superseded" / "REPORT.md"] if q.exists()).read_text())
N["orig_reported_p"] = f"{_m.group(1)}e-{_m.group(2)}"  # core-test p-value printed in the original REPORT.md (read from the file)
N["sprot_n"] = f"{sum(1 for l in open(B / 'data/sprot/sprot_combined.faa') if l.startswith('>')):,}"
# per-genome table
prow, nsig = [], 0
for g in CLADE:
    d = c100["per_genome"][g]
    nsig += d["fisher_p"] < 0.05
    N[f"p_{g}"] = sci(d["fisher_p"])
    N[f"len_{g}"] = f"{gst.loc[g, 'length_bp'] / 1000:.1f}"
    N[f"gc_{g}"] = pct(gst.loc[g, "gc"])
    prow.append([LABEL[g], N[f"len_{g}"], N[f"gc_{g}"], f"{d['CAG_E']} / {d['CAG_Q']}", f"{d['CAA_E']} / {d['CAA_Q']}", N[f"p_{g}"],
                 f"{t1i.loc[g, 'T80_CAG_E']} / {t1i.loc[g, 'T80_CAG_Q']}"])
    N[f"cag_{g}"] = f"{d['CAG_E']} E / {d['CAG_Q']} Q"
    N[f"caa_{g}"] = f"{d['CAA_E']} E / {d['CAA_Q']} Q"
    N[f"ncag_{g}"] = d["CAG_E"] + d["CAG_Q"]
N["n_sig_genomes"] = int(nsig)
N["per_genome_table"] = md_table(["Sequence", "Length (kb)", "GC", "T100 CAG E / Q", "T100 CAA E / Q", "Fisher p", "T80 CAG E / Q"], prow)
lo = [d["fisher_p"] for d in c100["leave_one_genome_out"].values()]
N["logo_min"], N["logo_max"] = sci(min(lo)), sci(max(lo))

# ------------------------------------------------------------------ anti-drift
for t in ["T80", "T100"]:
    a = anti[(anti.tier == t) & (anti.group == "clade")].iloc[0]
    N[f"{t}_ad_obs"] = int(a.CAG_at_Q_sites_observed)
    N[f"{t}_ad_exp"] = f"{a.CAG_at_Q_sites_expected_if_CAG_were_Gln:.1f}"
    N[f"{t}_ad_p"] = sci(a.p_obs_or_fewer)
    N[f"{t}_ad_nQ"] = int(a.n_Q_called_sites)
ctl = anti[(anti.tier == "T100") & (anti.group != "clade")]
N["ad_cal_min"], N["ad_cal_max"] = f"{ctl.obs_over_exp.min():.2f}", f"{ctl.obs_over_exp.max():.2f}"
N["ad_clade_ratio_T100"] = f"{anti[(anti.tier == 'T100') & (anti.group == 'clade')].obs_over_exp.iloc[0]:.3f}"
GN = {"clade": "Sukunaarchaeum clade", "ultra_reduced_ctrl": "6 endosymbionts", "archaeal_ctrl": "9 archaea", "bacterial_ctrl_labelled_archaeal": "5 bacteria (labelled archaeal/DPANN)"}
N["ad_table"] = md_table(["Tier", "Group", "Genomes", "Q-called sites", "CAG observed at Q sites", "CAG expected if CAG = Gln", "observed / expected", "P(observed or fewer)"],
                         [[r.tier, GN[r.group], r.n_genomes, r.n_Q_called_sites, r.CAG_at_Q_sites_observed, f"{r.CAG_at_Q_sites_expected_if_CAG_were_Gln:.1f}",
                           f"{r.obs_over_exp:.2f}", sci(r.p_obs_or_fewer)] for r in anti.itertuples()])

# ------------------------------------------------------------------ controls
def cgrow(tier, group, cod):
    r = cgr[(cgr.tier == tier) & (cgr.group == group) & (cgr.codon == cod)].iloc[0]
    return f"{int(r.E)} E / {int(r.Q)} Q ({pct(r.frac_E)}; CI {pct(r.ci_lo)}-{pct(r.ci_hi)})"
groups = ["clade (4 sequences)", "endosymbionts AT-rich (GC<30%: Nasuia, Zinderia, Carsonella, Sulcia)", "endosymbionts GC-rich (Hodgkinia, Tremblaya)",
          "endosymbionts all 6", "archaeal controls (9 archaea)", "bacterial controls labelled 'archaeal/DPANN' (5 bacteria)", "all 14 labelled 'archaeal/DPANN'"]
short = {"clade (4 sequences)": "Sukunaarchaeum clade (4 sequences)", groups[1]: "Endosymbionts, AT-rich (GC < 30%): Nasuia, Zinderia, Carsonella, Sulcia",
         groups[2]: "Endosymbionts, GC-rich: Hodgkinia, Tremblaya", groups[3]: "Endosymbionts, all 6", groups[4]: "Archaeal controls (9 archaea)",
         groups[5]: "Bacterial controls from the 'archaeal/DPANN' set (5 bacteria)", groups[6]: "All 14 genomes labelled 'archaeal/DPANN'"}
for tier in ["T100", "T80"]:
    N[f"ctl_table_{tier}"] = md_table(["Group", "CAG", "CAA"], [[short[g], cgrow(tier, g, "CAG"), cgrow(tier, g, "CAA")] for g in groups])
at = cgr[(cgr.tier == "T100") & (cgr.group == groups[1]) & (cgr.codon == "CAG")].iloc[0]
N["at_rich_T100_E"], N["at_rich_T100_Q"] = int(at.E), int(at.Q)
gcr = cgr[(cgr.tier == "T100") & (cgr.group == groups[2]) & (cgr.codon == "CAG")].iloc[0]
N["gc_rich_T100_CAG_n"] = int(gcr.E + gcr.Q)
endo = t1i[t1i.group == "ultra_reduced_ctrl"]
endo_o = orig.loc[endo.index]
for t in ["T100"]:
    N["endo_new_CAG"] = f"{int(endo[t + '_CAG_E'].sum())} E / {int(endo[t + '_CAG_Q'].sum())} Q"
    N["endo_old_CAG"] = f"{int(endo_o[t + '_CAG_E'].sum())} E / {int(endo_o[t + '_CAG_Q'].sum())} Q"
    N["endo_new_CAA"] = f"{int(endo[t + '_CAA_E'].sum())} E / {int(endo[t + '_CAA_Q'].sum())} Q"
    N["endo_old_CAA"] = f"{int(endo_o[t + '_CAA_E'].sum())} E / {int(endo_o[t + '_CAA_Q'].sum())} Q"
N["n_genomes_total"] = len(t1)
N["n_fid_identical"] = int((fid.n_columns_differing == 0).sum())
N["fid_differing"] = ", ".join(fid[fid.n_columns_differing > 0].genome)
N["n_fid_cols"] = int(fid.n_columns_compared.iloc[0])
code_rows = []
for r in code.itertuples():
    code_rows.append([r.organism, r.code_used_in_original, r.code_used_in_rerun, r.gff_evidence,
                      f"{r.tga_sites_homolog_top_is_W} of {r.tga_sites_code4_run}"])
N["code_table"] = md_table(["Endosymbiont", "Code in original run", "Code in rerun", "NCBI GFF", "UGA sites (>=3 homologs, code-4 run) whose top homolog residue is Trp"], code_rows)
nz = code[code.organism.str.contains("Nasuia")].iloc[0]
zi = code[code.organism.str.contains("Zinderia")].iloc[0]
N["nasuia_W"], N["nasuia_tga"] = int(nz.tga_sites_homolog_top_is_W), int(nz.tga_sites_code4_run)
N["zinderia_W"], N["zinderia_tga"] = int(zi.tga_sites_homolog_top_is_W), int(zi.tga_sites_code4_run)

# control labelling
lab = ann[ann.set.str.startswith("archaeal")]
N["n_ctrl_labelled"] = len(lab)
N["n_ctrl_arch"] = int((lab.domain == "Archaea").sum())
N["n_ctrl_bact"] = int((lab.domain == "Bacteria").sum())
bnames = lab[lab.domain == "Bacteria"]
N["bact_list"] = "; ".join(f"{g} ({r.lineage})" for g, r in bnames.iterrows())
for T in ["T80", "T90", "T100"]:
    nf = g3["fires_" + T] if "fires_" + T in g3 else None
    d = g3t[(g3t.group == "archaeal_dpann_ctrl") & (g3t[f"{T}_fires_p<0.01"])]
    N[f"fire_{T}_n"] = len(d)
    N[f"fire_{T}_bact"] = int((d.domain == "Bacteria").sum())
    N[f"fire_{T}_arch"] = int((d.domain == "Archaea").sum())
pool = g3["pooled_drift_14_controls"]
N["drift_T80_ratios"] = f"{pool['T80']['ratio_CAG_GAG']:.3f} vs {pool['T80']['ratio_CAA_GAA']:.3f}"
N["drift_T80_p"] = sci(pool["T80"]["pooled_fisher_p"])
N["drift_T90_ratios"] = f"{pool['T90']['ratio_CAG_GAG']:.3f} vs {pool['T90']['ratio_CAA_GAA']:.3f}"
N["drift_T90_p"] = sci(pool["T90"]["pooled_fisher_p"])
for T in ["T80", "T90", "T100"]:
    a = g3[T]["all_20_controls"]
    N[f"gc3_{T}_rho"] = f"{a['spearman_gc3_vs_drift'][0]:.2f}"
    N[f"gc3_{T}_p"] = f"{a['spearman_gc3_vs_drift'][1]:.2f}"
    N[f"cs_{T}_rho"] = f"{a['spearman_CAGshare_vs_drift'][0]:.2f}"
    N[f"cs_{T}_p"] = f"{a['spearman_CAGshare_vs_drift'][1]:.3f}"
    b14 = g3[T]["14_labelled_archaeal_dpann"]
    N[f"cs14_{T}_rho"] = f"{b14['spearman_CAGshare_vs_drift'][0]:.2f}"
    N[f"cs14_{T}_p"] = f"{b14['spearman_CAGshare_vs_drift'][1]:.3f}"
N["gc3_n"] = g3["n_genomes"]

# ------------------------------------------------------------------ exchange descriptive
pc, pt, ci = ex["pair_counts"], ex["point"], ex["gene_bootstrap_ci95"]
for k, v in pc.items():
    N[f"x_{k}"] = v
N["x_nfam"], N["x_nall4"] = ex["n_families"], ex["n_families_in_all_4_sequences"]
N["x_CAG_total"] = ex["totals"]["CAG"]
N["x_CAA_total"] = ex["totals"]["CAA"]
N["x_GAG_total"] = ex["totals"]["GAG"]
for key in ["frac_CAG_exchanges_to_CAA", "frac_GAG_exchanges_to_GAA", "frac_CAG_exchanges_to_Glu", "frac_CAA_exchanges_to_Glu"]:
    N["x_" + key] = f"{pct(pt[key])} (95% CI {pct(ci[key][0])}-{pct(ci[key][1])})"
N["x_OR1"] = f"{pt['OR_CAGCAA_vs_GAGGAA']:.2f} (95% CI {ci['OR_CAGCAA_vs_GAGGAA'][0]:.2f}-{ci['OR_CAGCAA_vs_GAGGAA'][1]:.2f})"
N["x_OR2"] = f"{pt['OR_CAGGlu_vs_CAAGlu']:.2f} (95% CI {ci['OR_CAGGlu_vs_CAAGlu'][0]:.2f}-{ci['OR_CAGGlu_vs_CAAGlu'][1]:.2f})"
N["x_fam_CAGGlu"] = ex["n_families_with_CAG_Glu_pair"]
N["x_boot_share1"] = f"{ex['share_bootstrap_OR_CAGCAA_vs_GAGGAA_ge_1']:.4f}"
N["x_boot_share2"] = f"{ex['share_bootstrap_OR_CAGGlu_vs_CAAGlu_le_1']:.4f}"
N["x_naive_p"] = sci(ex["naive_pair_level_fisher_p_not_valid"]["CAGCAA_vs_GAGGAA"])
N["x_orig_p"] = f"{json.loads((B / 'results/03b_pairwise_exchange_summary.json').read_text())['Fisher_CAG_CAA_vs_GAG_GAA']['p']:.3g}"
idv = ex["identity_to_AP040136_over_aligned_unmasked_columns"]
N["x_id_min"], N["x_id_max"] = f"{min(v['pct'] for v in idv.values()):.0f}", f"{max(v['pct'] for v in idv.values()):.0f}"
tb = ex["terminal_branch_lengths_subst_per_site"]
N["x_tb_min"], N["x_tb_max"] = f"{min(tb.values()):.2f}", f"{max(tb.values()):.2f}"
N["x_int_support"] = f"{ex['internal_branch_support_and_length'][0][0]:.0f}"
N["x_cag_top5"] = ", ".join(p for p, _ in ex["CAG_partners_top8"][:5])
N["x_gag_top5"] = ", ".join(p for p, _ in ex["GAG_partners_top8"][:5])
N["x_gag_6th"] = ex["GAG_partners_top8"][5][0]
N["x_gag_5th_n"] = ex["GAG_partners_top8"][4][1]
fl = []
names = {"TestA_CAG_GAG_vs_CAA_GAA": "A: CAG<->GAG vs CAA<->GAA (pooled)", "TestB_CAG_CAA_vs_GAG_GAA": "B: CAG<->CAA vs GAG<->GAA (pooled)",
         "TestC_dir_CAG_to_GAG_vs_CAA_to_GAA": "C: CAG->GAG vs CAA->GAA", "TestD_dir_GAG_to_CAG_vs_GAA_to_CAA": "D: GAG->CAG vs GAA->CAA",
         "TestE_dir_CAG_to_CAA_vs_GAG_to_GAA": "E: CAG->CAA vs GAG->GAA"}
for k, v in ex["fitch_parsimony_null"].items():
    lists = [x for x in v.values() if isinstance(x, list)]
    from scipy.stats import fisher_exact as _fe
    p2 = _fe([[lists[0][0], lists[0][1] - lists[0][0]], [lists[1][0], lists[1][1] - lists[1][0]]])[1]
    alt = "first class has fewer changes" if k in ("TestB_CAG_CAA_vs_GAG_GAA", "TestE_dir_CAG_to_CAA_vs_GAG_to_GAA") else "first class has more changes"
    fl.append([names[k], f"{lists[0][0]} / {lists[0][1]}", f"{lists[1][0]} / {lists[1][1]}", alt, f"{v['p']:.3g}", sci(p2)])
    N.setdefault("_fitch_p2", []).append(p2)
N["fitch_table"] = md_table(["Fitch-parsimony test on the 4-sequence tree", "changes / opportunities (first class)", "changes / opportunities (second class)", "alternative of the one-sided test", "one-sided p", "two-sided Fisher p"], fl)
N["fitch_n_sig2"] = sum(1 for x_ in N.pop("_fitch_p2") if x_ < 0.05)
fa = ex["fitch_parsimony_null"]["TestA_CAG_GAG_vs_CAA_GAA"]
_first = [[x for x in v.values() if isinstance(x, list)][0] for v in ex["fitch_parsimony_null"].values()]
N["fitch_cag_changes_total"] = sum(x[0] for x in _first)
N["fitch_opp_min"], N["fitch_opp_max"] = min(x[1] for x in _first), max(x[1] for x in _first)
_pB = ex["fitch_parsimony_null"]["TestB_CAG_CAA_vs_GAG_GAA"]["p"]
N["fitch_B_p"] = f"{_pB:.2g}"
N["fitch_B_bonf"] = f"{min(1.0, 5 * _pB):.3f}"
N["fitch_n_tests"] = len(ex["fitch_parsimony_null"])
N["fitch_n_sig"] = sum(1 for v in ex["fitch_parsimony_null"].values() if v["p"] < 0.05)

# ------------------------------------------------------------------ tRNA
tr = trna[trna.register_ok].copy()
tr["cls"] = tr.group.map({"clade": "Sukunaarchaeum clade", "archaeal_dpann_ctrl_as_labelled": "control", "ultra_reduced_ctrl": "control"}) + " / " + tr.domain.str.replace(" (clade)", "", regex=False)
trow = []
for (cls, iso, ac), d in tr.groupby(["cls", "isotype_by_anticodon", "anticodon"]):
    trow.append([cls, f"tRNA-{iso}({ac})", len(d), dist(d.p1_72), dist(d.p51_63)])
N["trna_table"] = md_table(["Genomes", "tRNA", "genes (register OK)", "1:72", "51:63"], trow)
cl = tr[tr.group == "clade"]
cug = cl[cl.anticodon == "CUG"]
uug = cl[cl.anticodon == "UUG"]
N["n_cug_clade"], N["n_cug_clade_gc"], N["n_cug_clade_5163"] = len(cug), int((cug.p1_72 == "G:C").sum()), int((cug.p51_63 == "G:C").sum())
N["n_uug_clade"], N["n_uug_clade_au"] = len(uug), int((uug.p1_72 == "A:U").sum())
N["uug_5163"] = dist(uug.p51_63)
N["cug_genomes"] = ", ".join(cug.genome)
ap = trna[(trna.genome == "AP040136") & (trna.anticodon == "CUG")].iloc[0]
N["ap_cug_locus"] = f"{ap.start}-{ap.end} ({ap.strand})"
N["ap_cug_score"] = f"{ap.inf_score:.1f}"
N["ap_cug_note"] = ap.note
N["ap_cug_isotypeCM"] = ap.isotype_CM
ac = tr[(tr.group != "clade") & (tr.domain == "Archaea")]
gln, glu = ac[ac.isotype_by_anticodon == "Gln"], ac[ac.isotype_by_anticodon == "Glu"]
N["arch_gln_n"], N["arch_glu_n"] = len(gln), len(glu)
N["arch_gln_au"] = int((gln.p1_72 == "A:U").sum())
N["arch_gln_gc5163"] = int((gln.p51_63 == "G:C").sum())
N["arch_glu_gc5163"] = int((glu.p51_63 == "G:C").sum())
N["arch_glu_gc172"] = int((glu.p1_72 == "G:C").sum())
N["n_trna_rows_all"] = len(trna)
N["n_trna_register_ok"] = int(trna.register_ok.sum())
gf = recall[recall.gff == "yes"]
N["gff_annot"], N["gff_recovered"] = int(gf.gff_gln_glu_trnas.sum()), int(gf.recovered_by_trnascan.sum())
orig_t2 = pd.read_csv(B / "results/04_trna_identity_elements.tsv", sep="\t")
N["orig_t2_rows"] = len(orig_t2)
N["orig_t2_ctrl_rows"] = int((orig_t2.group != "clade").sum())
N["orig_t2_mismatch"] = int((~orig_t2.p1_72.isin({"G:C", "C:G", "A:U", "U:A", "G:U", "U:G"})).sum())
N["orig_t2_wobble"] = int(orig_t2.p1_72.isin({"G:U", "U:G"}).sum())
key = ["AP040136", "ERZ28654971"]
for kk, v in darm.items():
    g = kk.split(":")[0]
    N[f"darm_{g}_best"] = f"{v['best'][0]}/19 with {v['best'][1]}"
    N[f"darm_{g}_next"] = f"{v['runner_up'][0]}/19 with {v['runner_up'][1]}"
    N[f"darm_{g}_uug"] = f"{v['vs_UUG'][0][0]}/19" if v["vs_UUG"] else "n/a"
    N[f"darm_{g}_best_n"] = v["best"][0]
au = Path(B / "results/trna_gatde/trna_AU_test.iqtree").read_text()
_m = re.search(r"Input data: (\d+) sequences with (\d+) nucleotide sites", au)
N["au_ntips"], N["au_cols"] = _m.group(1), _m.group(2)
_pau = {}
for ln in au.splitlines():
    t_ = [x for x in ln.split() if x not in ("+", "-")]
    if len(t_) == 8 and t_[0] in ("1", "2", "3") and re.fullmatch(r"-?\d+\.\d+", t_[1]):
        _pau[t_[0]] = float(t_[-1])  # order of candidate_trees.nwk: 1 unconstrained, 2 H1 (Gln origin), 3 H2 (Glu origin)
assert len(_pau) == 3, _pau
N["au_p_H1"], N["au_p_H2"] = f"{_pau['2']:.3f}", f"{_pau['3']:.3f}"
_c = (B / "results/trna_gatde/constraint_H1_GlnOrigin.nwk").read_text()
_cug = re.findall(r"clad_(\w+?)_CUG_\d+", _c)
_aln = {}
_n = None
for _l in (B / "results/trna_gatde/trna_masked_ac.aln.fna").read_text().splitlines():
    if _l.startswith(">"):
        _n = _l[1:]; _aln[_n] = ""
    else:
        _aln[_n] += _l.strip()
_par = {k: k for k in _aln}
def _f(x):
    while _par[x] != x:
        x = _par[x]
    return x
import itertools
for _a, _b in itertools.combinations(_aln, 2):
    if _a.split("_")[:2] != _b.split("_")[:2]:
        continue  # same genome only
    _cols = [(x, y) for x, y in zip(_aln[_a], _aln[_b]) if x not in "-Nn" and y not in "-Nn"]
    if len(_cols) >= 60 and all(x == y for x, y in _cols):
        _par[_f(_a)] = _f(_b)
N["au_ndistinct"] = len({_f(k) for k in _aln})
N["au_nredundant"] = len(_aln) - N["au_ndistinct"]
N["au_clade_cug"] = ", ".join(_cug) + (" only" if len(_cug) == 1 else "")

# ------------------------------------------------------------------ GatDE
ref_pass = pf[pf.kind == "archaeal_reference"].groupby(["gene", "family"]).passes_GA.agg(["sum", "count"])
cl_pf = pf[(pf.kind == "clade")]
def pfrow(q, fam):
    r = cl_pf[(cl_pf["query"] == q) & (cl_pf.family == fam)].iloc[0]
    return r
apE, apD = "CLADE_AP040136_GATE", "CLADE_AP040136_GATD"
for fam, q in [("GatB_N", apE), ("GAD", apE), ("GatB_Yqey", apE), ("GatD_N", apD), ("Asparaginase", apD), ("Asparaginase_C", apD)]:
    r = pfrow(q, fam)
    N[f"pf_{fam}"] = ("detected above GA: domain score %.1f (GA %.1f), i-E %s, %d%% of the model" % (r.dom_score, r.GA_domain_cutoff, sci(r.dom_iEvalue), round(100 * r.hmm_coverage))
                      if (r.passes_GA is True or str(r.passes_GA) == "True") else "not detected (no hit at E <= 10)")
    N[f"pfok_{fam}"] = f"{int(ref_pass.loc[('GATE' if fam in ['GatB_N', 'GAD', 'GatB_Yqey'] else 'GATD', fam), 'sum'])} of {int(ref_pass.loc[('GATE' if fam in ['GatB_N', 'GAD', 'GatB_Yqey'] else 'GATD', fam), 'count'])}"
rowsg = []
for fam, g in [("GatB_N", "GatE"), ("GAD", "GatE"), ("GatB_Yqey", "GatE"), ("GatD_N", "GatD"), ("Asparaginase", "GatD"), ("Asparaginase_C", "GatD")]:
    rowsg.append([g, fam, N[f"pf_{fam}"], N[f"pfok_{fam}"]])
N["pfam_table"] = md_table(["AP040136 protein", "Pfam domain", "AP040136 result", "archaeal Swiss-Prot references above GA"], rowsg)
e2 = cl_pf[(cl_pf["query"] == "CLADE_ERZ28654971_GATE") & (cl_pf.family == "GatB_N")].iloc[0]
N["erz_gate_len"] = int(e2.qlen)
N["erz_gate_gatbn"] = f"score {e2.dom_score:.1f}, i-E {sci(e2.dom_iEvalue)}"
N["ap_gate_len"] = int(pfrow(apE, "GatB_N").qlen)
N["ap_gatd_len"] = int(pfrow(apD, "Asparaginase").qlen)
pe = prof[(prof["query"] == apE)].sort_values("dom_score", ascending=False)
N["prof_gate_main"] = f"score {pe.iloc[0].dom_score:.0f}, i-E {sci(pe.iloc[0].dom_iEvalue)}, model columns {pe.iloc[0].model_from}-{pe.iloc[0].model_to}"
N["prof_gate_second"] = f"score {pe.iloc[1].dom_score:.0f}, i-E {sci(pe.iloc[1].dom_iEvalue)}, model columns {pe.iloc[1].model_from}-{pe.iloc[1].model_to} of {pe.iloc[1].model_len}"
N["prof_nrefs"] = int(pe.iloc[0].n_ref_seqs)
w = {x["window"]: x for x in gatd_json["GATE"]["windows"]}
for key_, nm in [("Cradle/Catalytic (1-300)", "cradle"), ("Helical/Linker (301-415)", "helical"), ("Tail/tRNA-binding (416-end)", "tail")]:
    N[f"gate_{nm}_id"], N[f"gate_{nm}_cov"] = f"{w[key_]['ident_pct']}%", f"{w[key_]['coverage_pct']}%"
wd = {x["window"]: x for x in gatd_json["GATD"]["windows"]}
N["gatd_nterm_id"] = f"{wd['N-term connector (1-120)']['ident_pct']}%"
N["gatd_core_id"] = f"{wd['Glutaminase core (121-end)']['ident_pct']}%"
for p in [101, 177, 178, 252]:
    N[f"site_{p}_ref"], N[f"site_{p}_ap"] = site5.loc[p, "METTH_residue"], site5.loc[p, "AP040136_residue"]
    N[f"site_{p}_frac"] = pct(site5.loc[p, "fraction_of_archaeal_refs_with_METTH_residue"], 0)
N["gate_conserved"] = f"{gatd_json['GATE']['conserved_matched']} of {gatd_json['GATE']['conserved_total']}"
N["gatd_conserved"] = f"{gatd_json['GATD']['conserved_matched']} of {gatd_json['GATD']['conserved_total']}"

# ------------------------------------------------------------------ clade membership
N["page_url"] = "https://conjectures.claude.com/genome-gazing/199"
_sel = re.search(r"if np_ >= (\d+) and dens >= ([\d.]+) and ql_ <= (\d+)", (B / "scripts/01e_fast_prefix_extract.py").read_text())
N["sel_min_prots"], N["sel_density"], N["sel_max_kb"] = _sel.group(1), _sel.group(2), str(int(_sel.group(3)) // 1000)
exec((F / "scripts/build_r3_text.py").read_text())


# ------------------------------------------------------------------ R8: subsets, residues, anti-drift calibration, GC-matched controls
r8 = json.loads((R / "r8_summary.json").read_text())
sub = pd.read_csv(R / "r8_subset_core_tests.tsv", sep="\t")
fmt_or = lambda x: "undefined (no CAG at Gln)" if not np.isfinite(x) else f"{x:.1f}"
srows = []
for r_ in sub.itertuples():
    key = "ap" if r_.set.startswith("AP040136") else "ct"
    N[f"{key}_{r_.tier}_CAG"] = f"{r_.CAG_E} E / {r_.CAG_Q} Q"
    N[f"{key}_{r_.tier}_CAA"] = f"{r_.CAA_E} E / {r_.CAA_Q} Q"
    N[f"{key}_{r_.tier}_p_strat"] = sci(r_.stratified_p_one_sided)
    N[f"{key}_{r_.tier}_p_pool"] = sci(r_.pooled_p_two_sided)
    N[f"{key}_{r_.tier}_ninf"] = r_.n_informative_clusters
    N[f"{key}_{r_.tier}_ncl"] = r_.n_clusters
    N[f"{key}_{r_.tier}_ci"] = f"{r_.boot_ci_lo:.0f}-{r_.boot_ci_hi:.0f}"
    srows.append([r_.set, r_.tier, N[f"{key}_{r_.tier}_CAG"], N[f"{key}_{r_.tier}_CAA"], fmt_or(r_.pooled_OR), sci(r_.pooled_p_two_sided),
                  f"{sci(r_.stratified_p_one_sided)} ({r_.n_informative_clusters} of {r_.n_clusters})", N[f"{key}_{r_.tier}_ci"]])
N["subset_table"] = md_table(["Sequences", "Threshold", "CAG E / Q", "CAA E / Q", "OR (pooled)", "p, pooled (two-sided)",
                              "p, gene-stratified exact, one-sided (informative clusters of all clusters)", "OR 95% CI, gene bootstrap (0.5 added)"], srows)
N["ap_T80_CAG_Eshare"] = pct(sub[(sub.set.str.startswith("AP")) & (sub.tier == "T80")].CAG_E.iloc[0] / (sub[(sub.set.str.startswith("AP")) & (sub.tier == "T80")][["CAG_E", "CAG_Q"]].sum(axis=1).iloc[0]))
N["ap_T80_CAA_Eshare"] = pct(sub[(sub.set.str.startswith("AP")) & (sub.tier == "T80")].CAA_E.iloc[0] / (sub[(sub.set.str.startswith("AP")) & (sub.tier == "T80")][["CAA_E", "CAA_Q"]].sum(axis=1).iloc[0]))
for T_ in ["T80", "T100"]:
    for cod in ["CAG", "CAA"]:
        N[f"nonEQ_{T_}_{cod}_clade"] = f"{r8[f'nonEQ_{T_}_{cod}_clade']} of {r8[f'total_{T_}_{cod}_clade']} ({pct(r8[f'nonEQ_{T_}_{cod}_clade'] / r8[f'total_{T_}_{cod}_clade'])})"
        N[f"nonEQ_{T_}_{cod}_controls"] = f"{r8[f'nonEQ_{T_}_{cod}_controls']} of {r8[f'total_{T_}_{cod}_controls']} ({pct(r8[f'nonEQ_{T_}_{cod}_controls'] / r8[f'total_{T_}_{cod}_controls'])})"
res80 = [x.split() for x in r8["residues_T80_CAG_clade"].split(", ")]
oth = [(a, int(n)) for a, n in res80 if a not in ("E", "Q")]
N["cag_T80_other_nres"] = len(oth)
N["cag_T80_other_top3"] = ", ".join(f"{a} {n}" for a, n in oth[:3])
N["res_T100_CAG_clade"] = r8["residues_T100_CAG_clade"]
N["res_T100_CAA_top"] = ", ".join(r8["residues_T100_CAA_clade"].split(", ")[:4])
adg = pd.read_csv(R / "r8_antidrift_per_genome.tsv", sep="\t")
for g_ in ["AP040136", "ERZ21818090", "ERZ28654971"]:
    x_ = adg[(adg.genome == g_) & (adg.tier == "T100")].iloc[0]
    N[f"adg_{g_}"] = f"{int(x_.CAG_observed)} observed against {x_.CAG_expected:.1f} expected at {int(x_.n_Q_called_sites)} Q-called sites (p = {sci(x_.p_obs_or_fewer)})"
for T_ in ["T80", "T100"]:
    N[f"ad_ctrl_ratio_min_{T_}"], N[f"ad_ctrl_ratio_max_{T_}"] = f"{r8[f'antidrift_ctrl_{T_}_ratio_min']:.2f}", f"{r8[f'antidrift_ctrl_{T_}_ratio_max']:.2f}"
    N[f"ad_clade_ratio_max_{T_}"] = f"{r8[f'antidrift_clade_{T_}_ratio_max']:.2f}"
    c_ = r8["antidrift_collapsed"][T_]
    N[f"acol_{T_}"] = f"{c_['CAG_columns_observed']} observed against {c_['CAG_columns_expected']} expected at {c_['n_columns']} alignment columns in {c_['n_gene_clusters']} gene clusters (p = {sci(c_['p_obs_or_fewer'])})"
N["ad_ctrl_min_genome"] = f"{r8['antidrift_ctrl_T100_min_genome']}"
_lo = adg[(adg.genome == r8["antidrift_ctrl_T100_min_genome"]) & (adg.tier == "T100")].iloc[0]
N["ad_ctrl_min_detail"] = f"{int(_lo.CAG_observed)} observed against {_lo.CAG_expected:.1f} expected at {int(_lo.n_Q_called_sites)} Q-called sites"
gcm = pd.read_csv(R / "r8_gc_matched_controls.tsv", sep="\t")
N["gc_clade_range"], N["gc_n_ctrl_le"] = r8["gc_clade_range"], r8["gc_ctrl_n_le_clade_max"]
N["gc_low_T80_CAG"], N["gc_low_T100_CAG"] = r8["gc_low_T80_CAG"], r8["gc_low_T100_CAG"]
N["gc_low_T80_CAG_share"], N["gc_low_T100_CAG_share"] = pct(r8["gc_low_T80_CAG_share"]), pct(r8["gc_low_T100_CAG_share"])
N["gc_low_T80_CAA"], N["gc_low_T100_CAA"] = r8["gc_low_T80_CAA"], r8["gc_low_T100_CAA"]
N["gc_low_names"] = ", ".join(r8["gc_ctrl_le_names"].split(", "))
N["gc_low_n_arch"] = int(sum(1 for g_ in r8["gc_ctrl_le_names"].split(", ") if gcm.set_index("genome").loc[g_, "domain"] == "Archaea"))
_c = gcm[gcm.group != "clade"].copy()
_c["sh80"] = _c.T80_CAG_E / (_c.T80_CAG_E + _c.T80_CAG_Q).clip(lower=1)
_mx = _c.loc[_c.sh80.idxmax()]
N["gc_ctrl_max_T80"] = f"{pct(_mx.sh80)} ({int(_mx.T80_CAG_E)} of {int(_mx.T80_CAG_E + _mx.T80_CAG_Q)} sites, {_mx.genome})"
rho_, p_, n_ = r8["gc_vs_CAG_Eshare_T100"]
N["gc_corr_T100"] = f"Spearman rho {rho_:.2f}, p = {sci(p_)}, n = {n_}"
rho_, p_, n_ = r8["gc_vs_CAG_Eshare_T80"]
N["gc_corr_T80"] = f"rho {rho_:.2f}, p = {p_:.2f}"
reg = pd.read_csv(R / "tests_registry.tsv", sep="\t")
regj = json.loads((R / "tests_registry.json").read_text())
fnum = lambda x: "-" if pd.isna(x) else sci(float(x))
N["registry_table"] = md_table(["Family", "Analysis", "Role", "tests", "smallest p", "largest p", "largest p x tests"],
                               [[r_.family, r_.analysis, r_.role, int(r_.n_tests), fnum(r_.smallest_p), fnum(r_.largest_p), fnum(r_.largest_p_x_n)] for r_ in reg.itertuples()])
N["reg_n_total"], N["reg_n_families"], N["reg_n_conf"], N["reg_n_expl"] = regj["n_total"], regj["n_families"], regj["n_confirmatory"], regj["n_exploratory"]
N["reg_bonf_conf"] = sci(regj["bonf_conf_all"])
N["reg_conf_largest_p"] = sci(max(reg[reg.family.isin(["F1", "F2", "F5"])].largest_p))
N["reg_bonf_F1"], N["reg_bonf_F2"], N["reg_bonf_F5"] = sci(regj["bonf_F1"]), sci(regj["bonf_F2"]), sci(regj["bonf_F5"])
_c = r8["antidrift_collapsed"]["T100"]
N["acol_obs_exp_T100"] = f"{_c['CAG_columns_observed']} CAG column observed against {_c['CAG_columns_expected']} expected at {_c['n_columns']} columns"
N["acol_p_T100"] = sci(r8["antidrift_collapsed"]["T100"]["p_obs_or_fewer"])
# ---- second verifier round
aps = pd.read_csv(R / "r8_ap040136_orf_sensitivity.tsv", sep="\t").set_index("tier")
for T_ in ["T80", "T90", "T100"]:
    N[f"ap_loo_{T_}"] = sci(aps.loc[T_, "loo_worst_p"])
    N[f"ap_worst3_{T_}"] = sci(aps.loc[T_, "worst3_p"])
    N[f"ap_runc_{T_}"] = sci(aps.loc[T_, "runcollapse_p"])
    N[f"ap_runc_counts_{T_}"] = aps.loc[T_, "runcollapse_counts"]
N["ap_nloo_T80"], N["ap_nloo_T100"] = int(aps.loc["T80", "n_loo_fits"]), int(aps.loc["T100", "n_loo_fits"])
N["ap_loo_orf_T80"] = aps.loc["T80", "loo_worst_orf"].split("|")[-1]
N["ap_loo_orf_T100"] = aps.loc["T100", "loo_worst_orf"].split("|")[-1]
N["ap_p_range"] = f"{N['ap_T80_p_strat']} (T80) to {N['ap_T100_p_strat']} (T100)"
N["ap_loo_range"] = f"{N['ap_loo_T80']} (T80) to {N['ap_loo_T100']} (T100)"
N["ap_claim_range"] = (f"{N['ap_T80_p_strat']} (T80), {N['ap_T90_p_strat']} (T90), {N['ap_T100_p_strat']} (T100); the worst case after removing any three "
                       f"informative ORFs is {N['ap_worst3_T80']}, {N['ap_worst3_T90']} and {N['ap_worst3_T100']}")
N["ap_n_triples"] = f"{int(aps.n_triples.sum())}"
_pc = r8["ap_page_criterion"]
N["ap_page_CAG"], N["ap_page_CAA"], N["ap_page_p"] = _pc["CAG"], _pc["CAA"], sci(_pc["fisher_p_two_sided"])
_p21 = core["T100"]["per_genome"]["ERZ21818090"]["fisher_p"]
N["p_ERZ21818090_T100"], N["p_ERZ21818090_bonf4"] = sci(_p21), f"{min(1.0, _p21 * 4):.3f}"
_ctl = cgr[(cgr.tier == "T100") & (cgr.codon == "CAA") & cgr.group.isin(["archaeal controls (9 archaea)", "bacterial controls labelled 'archaeal/DPANN' (5 bacteria)", "endosymbionts all 6", "endosymbionts GC-rich (Hodgkinia, Tremblaya)", "endosymbionts AT-rich (GC<30%: Nasuia, Zinderia, Carsonella, Sulcia)"])]
N["caa_ctrl_T100_range"] = f"{pct(_ctl.frac_E.min())} to {pct(_ctl.frac_E.max())}"
_ctl80 = cgr[(cgr.tier == "T80") & (cgr.codon == "CAA") & cgr.group.isin(["archaeal controls (9 archaea)", "bacterial controls labelled 'archaeal/DPANN' (5 bacteria)", "endosymbionts all 6", "endosymbionts GC-rich (Hodgkinia, Tremblaya)", "endosymbionts AT-rich (GC<30%: Nasuia, Zinderia, Carsonella, Sulcia)"])]
N["caa_ctrl_T80_range"] = f"{pct(_ctl80.frac_E.min())} to {pct(_ctl80.frac_E.max())}"
_cl = cgr[(cgr.tier == "T100") & (cgr.codon == "CAA") & (cgr.group == "clade (4 sequences)")].iloc[0]
N["caa_clade_T100"] = pct(_cl.frac_E)
_cl80 = cgr[(cgr.tier == "T80") & (cgr.codon == "CAA") & (cgr.group == "clade (4 sequences)")].iloc[0]
N["caa_clade_T80"] = pct(_cl80.frac_E)
N["resid_n_T80"], N["resid_n_T100"] = r8["resid_tests_n_T80"], r8["resid_tests_n_T100"]
_om = t1[(t1.T80_CAG_E + t1.T80_CAG_Q) < 3]
N["fig_omitted"] = "; ".join(f"{g_} ({int(e_)} E / {int(q_)} Q)" for g_, e_, q_ in zip(_om.genome, _om.T80_CAG_E, _om.T80_CAG_Q))
_cl_t = trna[trna.group == "clade"]
_uug = _cl_t[_cl_t.trnascan_type == "Gln"]
_uug = _uug[_uug.anticodon == "UUG"]
N["n_clade_uug_pseudo"], N["n_clade_uug"] = int(_uug.pseudo_flag.astype(str).eq("True").sum()), len(_uug)
_cug = _cl_t[_cl_t.anticodon == "CUG"]
N["clade_cug_flags"] = "; ".join(f"{r_.genome} tRNA({r_.anticodon}): " + ", ".join(x for x in [("pseudo" if str(r_.pseudo_flag) == "True" else ""), (f"isotype model {r_.isotype_CM}" if str(r_.isotype_mismatch_flag) == "True" else "")] if x) for r_ in _cug.itertuples())
_ctl_t = trna[trna.group != "clade"]
N["n_clade_trna"], N["n_ctrl_trna"] = len(_cl_t), len(_ctl_t)
N["n_clade_pseudo"] = int(_cl_t.pseudo_flag.astype(str).eq("True").sum()); N["n_ctrl_pseudo"] = int(_ctl_t.pseudo_flag.astype(str).eq("True").sum())
N["n_clade_mismatch"] = int(_cl_t.isotype_mismatch_flag.astype(str).eq("True").sum()); N["n_ctrl_mismatch"] = int(_ctl_t.isotype_mismatch_flag.astype(str).eq("True").sum())
N["n_trna_pseudo_all"] = int(trna.pseudo_flag.astype(str).eq("True").sum())
N["n_trna_mismatch_all"] = int(trna.isotype_mismatch_flag.astype(str).eq("True").sum())
N["n_trna_all"] = len(trna)
_lowc = gcm[gcm.genome.isin(r8["gc_ctrl_le_names"].split(", "))]
N["gc_low_n_bact"] = int(len(_lowc) - N["gc_low_n_arch"])
N["gc_low_range"] = f"{pct(_lowc.gc.min())}-{pct(_lowc.gc.max())}"
N["reg_n_resid"] = int(reg[reg.family == "F13"].n_tests.iloc[0])
N["reg_n_loo"] = int(reg[reg.family == "F2c"].n_tests.iloc[0])
N["reg_F2c_largest"] = sci(reg[reg.family == "F2c"].largest_p.iloc[0])
_gcm = pd.read_csv(R / "r8_gc_matched_controls.tsv", sep="\t")
_dp = _gcm[_gcm.group == "archaeal_dpann_ctrl"]
_endo = pd.read_csv(R / "r1_genome_stats.tsv", sep="\t")
_endo = _endo[_endo.group == "ultra_reduced_ctrl"]
_onp = pagef["controls_on_page"]
N["gc_n_page_ctrl"] = f"{sum(_onp[g_] for g_ in r8['gc_ctrl_le_names'].split(', '))}"
N["n_dpann_total"] = f"{len(_dp)}"
N["n_dpann_on_page"] = f"{int(sum(_onp[g] for g in _dp.genome))}"
N["n_endo_on_page"] = f"{int(sum(_onp[g] for g in _endo.genome))}"
N["n_endo_total"] = f"{len(_endo)}"
N["reg_n_nonrefit"] = f"{int(reg.n_tests.sum() - reg[reg.family == 'F2c'].n_tests.iloc[0])}"
N["reg_F2c_n"] = f"{int(reg[reg.family == 'F2c'].n_tests.iloc[0])}"
N["nonEQ_diff_T80"] = f"{100 * abs(r8['nonEQ_T80_CAG_clade'] / r8['total_T80_CAG_clade'] - r8['nonEQ_T80_CAA_clade'] / r8['total_T80_CAA_clade']):.0f}"
N["nonEQ_p_T100"], N["nonEQ_p_T80"] = f"{r8['nonEQ_CAG_vs_CAA_p_T100']:.2f}", f"{r8['nonEQ_CAG_vs_CAA_p_T80']:.2f}"
N["resid_enriched_T80"] = r8["resid_enriched_CAG_p05_T80"]
N["reg_bonf_F1_largest"] = sci(reg[reg.family == "F1"].largest_p.iloc[0])
N["tool_versions"] = "DIAMOND 2.2.9, MAFFT 7.526, IQ-TREE 3.1.4 (single-core build), HMMER 3.4, Infernal 1.1.5, tRNAscan-SE 2.0.12, Python 3.14.7 with Biopython 1.89, SciPy 1.18.1, pandas 3.1.2, NumPy 2.5.5, matplotlib 3.11.2"

# ------------------------------------------------------------------ misc
N["n_ctrl_total_endo"] = int((t1.group == "ultra_reduced_ctrl").sum())
N["date"] = "2026-12-20"
N["clade_lengths"] = "; ".join(f"{g} {N['len_' + g]} kb" for g in CLADE)

# ------------------------------------------------------------------ tables out
cols_keep = [c for c in t1.columns]
t1o = t1.copy()
t1o.insert(2, "domain", [ann.loc[g, "domain"] if g in ann.index else "Archaea (clade)" for g in t1o.genome])
t1o.insert(3, "genetic_code_used", [int(gst.loc[g, "code"]) for g in t1o.genome])
t1o.to_csv(F / "tables/TableS1_codon_meaning_rerun.tsv", sep="\t", index=False)
pd.read_csv(R / "r2_core_tests.tsv", sep="\t").to_csv(F / "tables/TableS3_core_tests_gene_level.tsv", sep="\t", index=False)

N["preprint_doi"] = "10.5281/zenodo.25463413"  # concept DOI of the Zenodo preprint record (assigned by Zenodo; not data-derived)
N["code_doi"] = "10.5281/zenodo.25463002"  # concept DOI of the GitHub/Zenodo code archive (assigned by Zenodo; not data-derived)

# ------------------------------------------------------------------ render
used = {}
def render(tmpl_path, out_path):
    txt = tmpl_path.read_text()
    def sub(m):
        k = m.group(1).strip()
        if k not in N:
            raise SystemExit(f"{tmpl_path.name}: missing key {k}")
        used[k] = str(N[k])
        return str(N[k])
    out = re.sub(r"\{\{([^}]+)\}\}", sub, txt)
    out_path.write_text(out)
    print("wrote", out_path, len(out), "chars")
render(TP / "REPORT_REVISED.md.tmpl", F / "REPORT_REVISED.md")
# feedback text: the pasted section (between the two marker lines) must stay under the form's 4,000-character cap
_fb = (TP / "ANTHROPIC_FEEDBACK_REVISED.txt.tmpl").read_text()
_m1, _m2 = "----- PASTE FROM THE NEXT LINE -----\n", "----- END OF PASTED TEXT -----"
_body = _fb[_fb.index(_m1) + len(_m1): _fb.index(_m2)]
_body = re.sub(r"\{\{([^}]+)\}\}", lambda m_: str(N[m_.group(1).strip()]), _body).rstrip("\n")
assert _body.isascii(), "feedback text must be ASCII so characters = bytes"
N["feedback_chars"] = f"{len(_body):,}"
assert len(_body) <= 3900, f"feedback text is {len(_body)} characters (cap 4,000; margin 100)"
N["feedback_chars_raw"] = len(_body)
render(TP / "ANTHROPIC_FEEDBACK_REVISED.txt.tmpl", F / "ANTHROPIC_FEEDBACK_REVISED.txt")
render(TP / "FIX_LOG.md.tmpl", F / "FIX_LOG.md")
render(TP / "README.md.tmpl", B / "README.md")
(F / "numbers_used.json").write_text(json.dumps(used, indent=1))
(F / "numbers_all.json").write_text(json.dumps({k: str(v) for k, v in N.items()}, indent=1))
