#!/usr/bin/env python3
"""R8: post-review robustness checks that NARROW the claim instead of enlarging the data (no new sequence data, light compute).

  A. Primary analysis restricted to the published genome AP040136 (no metagenome-contig membership question), and to the three
     contigs alone, with the same gene-level tests as R2 (clusters = single ORFs for AP040136; ortholog family or ORF for contigs).
  B. Which residues CAG and CAA actually sit at, at ALL conserved sites (not only E/Q): is CAG a "Glu" codon or just "not Gln"?
  C. Anti-drift expectation: per genome (all 24) and ortholog-collapsed for the clade, so the p-value does not rest on
     independent-site counting, and so the spread of the controls gives an empirical calibration.
  D. Low-GC controls (file name keeps 'gc_matched'): do low-GC controls read CAG as Glu?  (AT-rich endosymbionts give only a few CAG sites.)
Input : audit/fix/results/r1_persite.tsv.gz, r1_genome_stats.tsv, tables/control_annotation.tsv (R1/R2 outputs)
Output: audit/fix/results/r8_*.tsv / r8_summary.json
"""
from pathlib import Path

# reuse the data-loading preamble and test helpers of R2 (defines sites, TIERS, annotate_clade, stratified_exact, boot_or, ...)
_src = (Path(__file__).resolve().parent / "r2_gene_level_tests.py").read_text().split(
    "# ------------------------------------------------------------------ 1. clade core tests")[0]
exec(compile(_src, "r2_preamble", "exec"))

import itertools  # noqa: E402
import json  # noqa: E402

out = {}
CONTIGS = ["ERZ28654971", "ERZ21818090", "ERZ925373"]
gs = pd.read_csv(R / "r1_genome_stats.tsv", sep="\t").set_index("genome")
ann = pd.read_csv(B / "audit/fix/tables/control_annotation.tsv", sep="\t").set_index("genome")

# ------------------------------------------------------------------ A. AP040136 alone; contigs alone
rows = []
for label, genomes in [("AP040136 genome alone", ["AP040136"]), ("3 metagenome contigs alone", CONTIGS)]:
    base = sites[sites.genome.isin(genomes)].copy()
    if label.startswith("AP040136"):
        base["cluster"] = base.orf
        base["site_key"] = base.orf + ":" + base.qpos.astype(str) + ":" + base.codon
    else:
        base = annotate_clade(base)
    for t in TIERS:
        d = base[base[t] & base.codon.isin(["CAG", "CAA"]) & base.top_aa.isin(["E", "Q"])]
        cnt = lambda cod, aa: int(((d.codon == cod) & (d.top_aa == aa)).sum())
        a, b, c, dd = cnt("CAG", "E"), cnt("CAG", "Q"), cnt("CAA", "E"), cnt("CAA", "Q")
        o_p, p_p = stats.fisher_exact([[a, b], [c, dd]])
        M = cluster_matrix(base, t)
        p_s, mh, n_inf = stratified_exact(M)
        lo, hi, pb = boot_or(M)
        rows.append(dict(set=label, tier=t, CAG_E=a, CAG_Q=b, CAA_E=c, CAA_Q=dd, pooled_OR=o_p, pooled_p_two_sided=p_p, n_clusters=len(M),
                         n_informative_clusters=n_inf, stratified_p_one_sided=p_s, MH_OR=mh, boot_OR_corrected=or_hat(a, b, c, dd),
                         boot_ci_lo=lo, boot_ci_hi=hi, share_boot_OR_le_1=pb))
A = pd.DataFrame(rows)
A.to_csv(R / "r8_subset_core_tests.tsv", sep="\t", index=False)
print(A.to_string(index=False, float_format=lambda x: f"{x:.3g}"))

# ------------------------------------------------------------------ A2. AP040136 alone: ORF-level dependence (clusters are single ORFs there)
ap = sites[sites.genome == "AP040136"].copy()
ap["cluster"] = ap.orf
srows = []
for t in TIERS:
    d = ap[ap[t] & ap.codon.isin(["CAG", "CAA"]) & ap.top_aa.isin(["E", "Q"])]
    g = d.groupby(["cluster", "codon", "top_aa"]).size().unstack(["codon", "top_aa"], fill_value=0)
    for col in [("CAG", "E"), ("CAG", "Q"), ("CAA", "E"), ("CAA", "Q")]:
        if col not in g.columns:
            g[col] = 0
    g = g[[("CAG", "E"), ("CAG", "Q"), ("CAA", "E"), ("CAA", "Q")]]
    M, names = g.to_numpy(), list(g.index)
    p_all, _, n_inf = stratified_exact(M)
    # (i) leave one ORF out: worst (largest) p over all ORFs
    loo = [(stratified_exact(np.delete(M, i, axis=0))[0], names[i]) for i in range(len(M))]
    worst = max(loo)
    # (ii) worst case over every set of three informative ORFs removed (exhaustive; no tie-breaking involved)
    inf_idx = [i for i, (a_, b_, c_, d_) in enumerate(M) if (a_ + b_) > 0 and (c_ + d_) > 0 and (a_ + c_) > 0 and (b_ + d_) > 0]
    triples = list(itertools.combinations(inf_idx, 3))
    worst3 = max((stratified_exact(np.delete(M, list(tr), axis=0))[0], tr) for tr in triples)
    p3 = worst3[0]
    # (iii) collapse neighbouring sites: within an ORF, sites with the same codon and same E/Q call within 10 aa count once
    dd = d.sort_values(["cluster", "codon", "top_aa", "qpos"]).copy()
    keep, last = [], {}
    for r_ in dd.itertuples():
        k = (r_.cluster, r_.codon, r_.top_aa)
        if k in last and r_.qpos - last[k] <= 10:
            last[k] = r_.qpos
            keep.append(False)
        else:
            last[k] = r_.qpos
            keep.append(True)
    dc = dd[keep]
    Mc = dc.groupby(["cluster", "codon", "top_aa"]).size().unstack(["codon", "top_aa"], fill_value=0)
    for col in [("CAG", "E"), ("CAG", "Q"), ("CAA", "E"), ("CAA", "Q")]:
        if col not in Mc.columns:
            Mc[col] = 0
    Mc = Mc[[("CAG", "E"), ("CAG", "Q"), ("CAA", "E"), ("CAA", "Q")]].to_numpy()
    pc = stratified_exact(Mc)[0]
    cc = Mc.sum(axis=0)
    srows.append(dict(tier=t, p_reported=p_all, n_informative_orfs=n_inf, loo_worst_p=worst[0], loo_worst_orf=worst[1], n_loo_fits=len(M),
                      worst3_p=p3, n_triples=len(triples), runcollapse_p=pc, runcollapse_counts=f"CAG {cc[0]} E / {cc[1]} Q; CAA {cc[2]} E / {cc[3]} Q"))
APS = pd.DataFrame(srows)
APS.to_csv(R / "r8_ap040136_orf_sensitivity.tsv", sep="\t", index=False)
print(APS.to_string(index=False))
for r_ in APS.itertuples():
    out[f"ap_loo_worst_p_{r_.tier}"] = float(r_.loo_worst_p)
    out[f"ap_worst3_p_{r_.tier}"] = float(r_.worst3_p)
    out[f"ap_runcollapse_p_{r_.tier}"] = float(r_.runcollapse_p)
    out[f"ap_runcollapse_counts_{r_.tier}"] = r_.runcollapse_counts
    out[f"ap_n_loo_fits_{r_.tier}"] = int(r_.n_loo_fits)

# Glu share of CAG and CAA in AP040136 alone with an ORF-bootstrap 95% CI (read by fig1_revised.py panel A)
gsr = []
for t in ["T80", "T100"]:
    d = ap[ap[t] & ap.codon.isin(["CAG", "CAA"]) & ap.top_aa.isin(["E", "Q"])]
    for cod in ["CAG", "CAA"]:
        x = d[d.codon == cod]
        M_ = x.groupby(["cluster", "top_aa"]).size().unstack(fill_value=0).reindex(columns=["E", "Q"], fill_value=0).to_numpy()
        idx = rng.integers(0, len(M_), (NBOOT, len(M_)))
        S_ = M_[idx].sum(axis=1)
        fr = S_[:, 0] / np.maximum(1, S_.sum(axis=1))
        e_, q_ = int(M_[:, 0].sum()), int(M_[:, 1].sum())
        gsr.append(dict(tier=t, codon=cod, E=e_, Q=q_, frac_E=e_ / max(1, e_ + q_), ci_lo=np.percentile(fr, 2.5), ci_hi=np.percentile(fr, 97.5), n_orfs=len(M_)))
pd.DataFrame(gsr).to_csv(R / "r8_ap040136_glu_share.tsv", sep="\t", index=False)

# AP040136 alone under the page's own DIAMOND criterion (>=10 reference homologs, >=80% agreement); Fisher only
pc = ap[(ap.n_hom >= 10) & (ap.frac_exact >= 0.80) & ap.codon.isin(["CAG", "CAA"]) & ap.top_aa.isin(["E", "Q"])]
cc_ = lambda cod, aa: int(((pc.codon == cod) & (pc.top_aa == aa)).sum())
x_ = [cc_("CAG", "E"), cc_("CAG", "Q"), cc_("CAA", "E"), cc_("CAA", "Q")]
out["ap_page_criterion"] = dict(CAG=f"{x_[0]} E / {x_[1]} Q", CAA=f"{x_[2]} E / {x_[3]} Q", fisher_p_two_sided=float(stats.fisher_exact([[x_[0], x_[1]], [x_[2], x_[3]]])[1]))

# ------------------------------------------------------------------ B. residue breakdown at all conserved sites
cl_g = list(gs[gs.group == "clade"].index)
ctrl_arch = [g for g in ann.index if ann.loc[g, "set"].startswith("archaeal") and ann.loc[g, "domain"] == "Archaea"]
ctrl_bact = [g for g in ann.index if ann.loc[g, "set"].startswith("archaeal") and ann.loc[g, "domain"] == "Bacteria"]
ctrl_endo = list(gs[gs.group == "ultra_reduced_ctrl"].index)
brow = []
for gl, genomes in [("clade (4 sequences)", cl_g), ("9 archaea", ctrl_arch), ("5 bacteria", ctrl_bact), ("6 endosymbionts", ctrl_endo)]:
    for t in ["T80", "T100"]:
        d = sites[sites[t] & sites.genome.isin(genomes) & sites.codon.isin(["CAG", "CAA"])]
        for cod in ["CAG", "CAA"]:
            vc = d[d.codon == cod].top_aa.value_counts()
            tot = int(vc.sum())
            for aa, n in vc.items():
                brow.append(dict(group=gl, tier=t, codon=cod, conserved_residue=aa, n_sites=int(n), share=n / tot, total_sites=tot))
Bdf = pd.DataFrame(brow)
Bdf.to_csv(R / "r8_residue_breakdown.tsv", sep="\t", index=False)
for t in ["T80", "T100"]:
    for cod in ["CAG", "CAA"]:
        x = Bdf[(Bdf.group == "clade (4 sequences)") & (Bdf.tier == t) & (Bdf.codon == cod)].sort_values("n_sites", ascending=False)
        out[f"residues_{t}_{cod}_clade"] = ", ".join(f"{r.conserved_residue} {r.n_sites}" for r in x.itertuples())
        out[f"nonEQ_{t}_{cod}_clade"] = int(x[~x.conserved_residue.isin(["E", "Q"])].n_sites.sum())
        out[f"total_{t}_{cod}_clade"] = int(x.n_sites.sum())
        y = Bdf[(Bdf.group.isin(["9 archaea", "5 bacteria", "6 endosymbionts"])) & (Bdf.tier == t) & (Bdf.codon == cod)]
        out[f"nonEQ_{t}_{cod}_controls"] = int(y[~y.conserved_residue.isin(["E", "Q"])].n_sites.sum())
        out[f"total_{t}_{cod}_controls"] = int(y.n_sites.sum())

# per-residue comparison CAG vs CAA in the clade (site level, pooled; descriptive, uncorrected) and share of sites that are neither E nor Q
rt = []
for t in ["T80", "T100"]:
    x = Bdf[(Bdf.group == "clade (4 sequences)") & (Bdf.tier == t)]
    nG, nA = int(x[x.codon == "CAG"].n_sites.sum()), int(x[x.codon == "CAA"].n_sites.sum())
    for aa in sorted(x.conserved_residue.unique()):
        g = int(x[(x.codon == "CAG") & (x.conserved_residue == aa)].n_sites.sum())
        a = int(x[(x.codon == "CAA") & (x.conserved_residue == aa)].n_sites.sum())
        o_, p_ = stats.fisher_exact([[g, nG - g], [a, nA - a]])
        rt.append(dict(tier=t, residue=aa, CAG_sites=g, CAG_total=nG, CAA_sites=a, CAA_total=nA, CAG_share=g / nG, CAA_share=a / nA, fisher_p_two_sided=p_))
    ne = lambda c: int(x[(x.codon == c) & ~x.conserved_residue.isin(["E", "Q"])].n_sites.sum())
    o_, p_ = stats.fisher_exact([[ne("CAG"), nG - ne("CAG")], [ne("CAA"), nA - ne("CAA")]])
    out[f"nonEQ_CAG_vs_CAA_p_{t}"] = float(p_)
RT = pd.DataFrame(rt)
RT.to_csv(R / "r8_residue_tests.tsv", sep="\t", index=False)
for t in ["T80", "T100"]:
    y = RT[(RT.tier == t) & ~RT.residue.isin(["E", "Q"])]
    out[f"resid_tests_n_{t}"] = len(y)
    z = y.sort_values("fisher_p_two_sided").iloc[0]
    out[f"resid_top_{t}"] = dict(residue=z.residue, CAG=f"{z.CAG_sites} of {z.CAG_total}", CAA=f"{z.CAA_sites} of {z.CAA_total}", p=float(z.fisher_p_two_sided))
    out[f"resid_n_p05_{t}"] = int((y.fisher_p_two_sided < 0.05).sum())
    out[f"resid_enriched_CAG_p05_{t}"] = ", ".join(f"{r.residue} ({r.CAG_sites}/{r.CAG_total} vs {r.CAA_sites}/{r.CAA_total}, p = {r.fisher_p_two_sided:.3f})" for r in y[(y.fisher_p_two_sided < 0.05) & (y.CAG_share > y.CAA_share)].itertuples())

# ------------------------------------------------------------------ C. anti-drift: per genome, and ortholog-collapsed clade
adr = []
for g in gs.index:
    share = gs.loc[g, "tot_CAG"] / (gs.loc[g, "tot_CAG"] + gs.loc[g, "tot_CAA"])
    for t in TIERS:
        d = sites[(sites.genome == g) & sites[t] & sites.codon.isin(["CAG", "CAA"]) & (sites.top_aa == "Q")]
        nq, obs = len(d), int((d.codon == "CAG").sum())
        exp = nq * share
        p = float(stats.binom.cdf(obs, nq, share)) if nq else np.nan
        adr.append(dict(genome=g, group=gs.loc[g, "group"], tier=t, CAG_share_of_CAGplusCAA=share, n_Q_called_sites=nq, CAG_observed=obs,
                        CAG_expected=exp, obs_over_exp=obs / exp if exp else np.nan, p_obs_or_fewer=p))
ADR = pd.DataFrame(adr)
ADR.to_csv(R / "r8_antidrift_per_genome.tsv", sep="\t", index=False)
ctl = ADR[(ADR.group != "clade") & (ADR.n_Q_called_sites >= 30)]
for t in TIERS:
    x = ctl[ctl.tier == t]
    out[f"antidrift_ctrl_{t}_n_genomes"] = len(x)
    out[f"antidrift_ctrl_{t}_ratio_min"] = round(float(x.obs_over_exp.min()), 2)
    out[f"antidrift_ctrl_{t}_ratio_max"] = round(float(x.obs_over_exp.max()), 2)
    out[f"antidrift_ctrl_{t}_min_genome"] = x.loc[x.obs_over_exp.idxmin(), "genome"]
    y = ADR[(ADR.group == "clade") & (ADR.tier == t)]
    out[f"antidrift_clade_{t}_ratio_max"] = round(float(y.obs_over_exp.max()), 2)
# ortholog-collapsed: one Bernoulli per alignment column (any CAG among the clade sequences that have a Q-called site there)
coll = {}
for t in TIERS:
    d = annotate_clade(sites[(sites.group == "clade") & sites[t] & sites.codon.isin(["CAG", "CAA"]) & (sites.top_aa == "Q")])
    d["col"] = d.site_key.str.rsplit(":", n=1).str[0]
    share = {g: gs.loc[g, "tot_CAG"] / (gs.loc[g, "tot_CAG"] + gs.loc[g, "tot_CAA"]) for g in cl_g}
    cols_p, cols_obs, cl_of = [], 0, []
    for col, dd_ in d.groupby("col"):
        gl_ = dd_.drop_duplicates("genome")
        p_any = 1.0 - float(np.prod([1 - share[g] for g in gl_.genome]))
        cols_p.append(p_any)
        cols_obs += int((dd_.codon == "CAG").any())
        cl_of.append(dd_.cluster.iloc[0])
    pm = np.array([1.0])
    for p_ in cols_p:
        pm = np.convolve(pm, [1 - p_, p_])
    coll[t] = dict(n_columns=len(cols_p), n_gene_clusters=len(set(cl_of)), CAG_columns_observed=cols_obs,
                   CAG_columns_expected=round(float(sum(cols_p)), 1), p_obs_or_fewer=float(pm[:cols_obs + 1].sum()))
out["antidrift_collapsed"] = coll
print(ADR[ADR.tier == "T100"].to_string(index=False, float_format=lambda x: f"{x:.3g}"))
print(json.dumps(coll, indent=1))

# ------------------------------------------------------------------ D. low-GC controls (output file name keeps 'gc_matched')
drow = []
for g in gs.index:
    r_ = dict(genome=g, group=gs.loc[g, "group"], domain=("Archaea (clade)" if g in cl_g else ann.loc[g, "domain"] if g in ann.index else "Bacteria"),
              gc=gs.loc[g, "gc"], gc3=gs.loc[g, "gc3"])
    for t in ["T80", "T100"]:
        d = sites[(sites.genome == g) & sites[t] & sites.top_aa.isin(["E", "Q"])]
        for cod in ["CAG", "CAA"]:
            e = int(((d.codon == cod) & (d.top_aa == "E")).sum())
            q = int(((d.codon == cod) & (d.top_aa == "Q")).sum())
            r_[f"{t}_{cod}_E"], r_[f"{t}_{cod}_Q"] = e, q
    drow.append(r_)
D = pd.DataFrame(drow).sort_values("gc")
D.to_csv(R / "r8_gc_matched_controls.tsv", sep="\t", index=False)
ctrl = D[D.group != "clade"]
cmax = float(D[D.group == "clade"].gc.max())
low = ctrl[ctrl.gc <= cmax]
out["gc_clade_range"] = f"{D[D.group == 'clade'].gc.min() * 100:.1f}-{cmax * 100:.1f}%"
out["gc_ctrl_n_le_clade_max"] = len(low)
out["gc_ctrl_le_names"] = ", ".join(low.genome)
for t in ["T80", "T100"]:
    out[f"gc_low_{t}_CAG"] = f"{int(low[f'{t}_CAG_E'].sum())} E / {int(low[f'{t}_CAG_Q'].sum())} Q"
    out[f"gc_low_{t}_CAA"] = f"{int(low[f'{t}_CAA_E'].sum())} E / {int(low[f'{t}_CAA_Q'].sum())} Q"
    e, q = low[f"{t}_CAG_E"].sum(), low[f"{t}_CAG_Q"].sum()
    out[f"gc_low_{t}_CAG_share"] = float(e / max(1, e + q))
    sh = ctrl.apply(lambda r: r[f"{t}_CAG_E"] / max(1, r[f"{t}_CAG_E"] + r[f"{t}_CAG_Q"]), axis=1)
    rho, p = stats.spearmanr(ctrl.gc, sh)
    out[f"gc_vs_CAG_Eshare_{t}"] = [float(rho), float(p), len(ctrl)]
    out[f"gc_ctrl_{t}_max_CAG_Eshare"] = float(sh.max())
print(D[["genome", "group", "domain", "gc", "gc3", "T100_CAG_E", "T100_CAG_Q", "T80_CAG_E", "T80_CAG_Q"]].to_string(index=False, float_format=lambda x: f"{x:.3f}"))

(R / "r8_summary.json").write_text(json.dumps(out, indent=2, default=str))
print(json.dumps(out, indent=1, default=str)[:3000])
