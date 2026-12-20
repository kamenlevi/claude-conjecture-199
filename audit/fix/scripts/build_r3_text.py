# Executed inside build_report.py (shares N, r3, pagem, CLADE, pct). Produces the R3_* text keys from r3_membership_summary.json.
if r3 is None:
    for k_ in ["R3_SECTION", "R3_SHORT", "R3_STATUS", "R3_LOG", "R3_CLAIM", "R3_ASSESS"]:
        N[k_] = "[R3 PENDING]"
else:
    sm = r3["smallest_clade_containing_all_clade_taxa"]
    N["r3_markers"] = ", ".join(f"{g} {r3['markers_found'][g]}" for g in CLADE)
    n_ref_orgs = r3["n_taxa"] - len(CLADE) - 9  # 9 local archaeal controls (control_annotation.tsv: 9 archaea)
    assert n_ref_orgs == 22
    mono = (r3["support_all_clade_taxa_one_split"] is not None and not sm["non_clade_tips"] and sm["n_tips"] == len(CLADE))
    N["r3_ref_orgs"] = n_ref_orgs
    N["r3_clade_ufboot"] = f"{r3['support_all_clade_taxa_one_split']:.0f}" if mono else "n/a"
    N["r3_erz925373_res"] = r3["nongap_residues_in_supermatrix"]["ERZ925373"]
    N["r3_erz925373_fam"] = r3["families_with_data"]["ERZ925373"]
    N["r3_ap_res"] = r3["nongap_residues_in_supermatrix"]["AP040136"]
    N["r3_ap_fam"] = r3["families_with_data"]["AP040136"]
    others = {g: v for g, v in r3["mrca_of_other_clade_taxa_excluding"].items() if not v["non_clade_tips"]}
    # internal arrangement: which 3 of the 4 form a clade without the 4th
    def _join(l):
        return ", ".join(l[:-1]) + " and " + l[-1]
    N["r3_internal"] = "; ".join(f"{_join([g_ for g_ in CLADE if g_ != ex_])} group together to the exclusion of {ex_} (UFBoot {v['support']:.0f})" for ex_, v in others.items())
    from Bio import Phylo as _Ph
    _t = _Ph.read(str(R / "r3/rp_tree.treefile"), "newick")
    _tl = {t_.name: t_.branch_length for t_ in _t.get_terminals()}
    _cl = [_tl[g_] for g_ in CLADE]
    _ot = sorted(v_ for k_, v_ in _tl.items() if k_ not in CLADE)
    N["r3_tb_clade"] = f"{min(_cl):.2f}-{max(_cl):.2f}"
    N["r3_tb_other_median"] = f"{_ot[len(_ot) // 2]:.2f}"
    N["r3_tb_other_max"] = f"{_ot[-1]:.2f}"
    import re as _re
    _src = (B / "scripts/01e_fast_prefix_extract.py").read_text()
    _pf = []
    for _g in CLADE[1:]:
        _m = _re.search(r'\("' + _g + r'", "[^"]+", (\d+), (\d+)\)', _src)
        _pf.append(f"{_g}: first {_m.group(1)} MB, contigs of at least {int(_m.group(2)) // 1000} kb")
    PREFIX = "; ".join(_pf)
    sec = f"""**Selection rule used for the contigs (`scripts/01e`).** For each source assembly the contigs were ranked by the number of distinct AP040136 proteins they hit; a contig among the top five was kept if it hit at least {N['sel_min_prots']} distinct AP040136 proteins, at a density of at least {N['sel_density']} per 10 kb, and was at most {N['sel_max_kb']} kb long. That is a similarity filter, not a purity check: it does not show that a contig comes from the same organism or lineage as AP040136, and no assembly-level purity test (coverage, GC and tetranucleotide consistency, read mapping) was run. For the three source assemblies the script also read only a prefix of each file ({PREFIX}) and screened only contigs above a minimum length, so the search was not exhaustive. The contigs are single metagenome contigs, not genomes.

**Page check.** The page lists all three contig accessions ({', '.join(CLADE[1:])}) among the sources of its relatives (accession level only; the page does not publish contig identifiers, so it cannot be confirmed that the contigs picked by the similarity filter are the same ones the page used). The page reports marker-tree support of {N['page_marker_support']} for its {N['page_n_relatives']} relatives, and describes their genomes as 12 metagenome contigs including at least two that form complete circles: that the relatives are contigs is the page's own description, not a finding here; what is added is that the three contigs used here cannot be matched to the page's, were selected by similarity, and have no purity check.

**Ribosomal-protein tree (new).** Ribosomal-protein families were found in every sequence with family-specific profile HMMs built from archaeal Swiss-Prot references (E <= 1e-5), aligned with MAFFT, trimmed of columns with more than half gaps and concatenated into a {r3['n_taxa']}-taxon, {r3['n_columns']}-column supermatrix from {r3['n_families_used']} families: the four clade sequences, the {N['n_ctrl_arch']} archaeal control genomes and {n_ref_orgs} archaeal reference organisms from Swiss-Prot. CAG and CAA codons were masked in the clade sequences before translation, so no codon-meaning assumption enters the tree. Markers per sequence: {N['r3_markers']}; ERZ925373 contributes only {N['r3_erz925373_fam']} families ({N['r3_erz925373_res']} aligned residues) against {N['r3_ap_fam']} families ({N['r3_ap_res']} residues) for AP040136. IQ-TREE, LG+G4, 1,000 ultrafast bootstraps (UFBoot), one thread.
"""
    if mono:
        sec += f"""
**Result.** The four clade sequences form a single clade with UFBoot {N['r3_clade_ufboot']} that contains none of the other {r3['n_taxa'] - len(CLADE)} taxa. Inside it, {N['r3_internal']}; relationships inside the clade are not interpreted here (the sequences carry very different numbers of markers). This is consistent with the three contigs belonging to the same lineage as AP040136, and it is independent of the CAG signal.

**Why this is consistency and not proof.** (i) All four sequences sit on long branches (terminal branches {N['r3_tb_clade']} substitutions per site in this tree, against a median of {N['r3_tb_other_median']} and a maximum of {N['r3_tb_other_max']} for the other {r3['n_taxa'] - len(CLADE)} taxa) and the tree uses a single site-homogeneous model (LG+G4), and the four clade sequences have the four longest terminal branches in the tree, so a long-branch attraction artefact (long branches grouping together whatever their origin) cannot be excluded and the bootstrap value should be read with that in mind; a site-heterogeneous model (for example C60 with a PMSF approximation) would be the usual check and was not run. (ii) ERZ925373 has {N['r3_erz925373_fam']} markers. (iii) The tree contains none of the page's other relatives (the page lists three NCBI relatives, GCA_041442895.1, GCA_041443065.1 and GCA_041447055.1, and GCA_041443045.1 as the possible sister genome; downloads of the first two were attempted and the zip files in `audit/downloads/ncbi_relatives/` are truncated and were not used; the other two were not attempted), so the placement of the clade relative to those relatives was not tested. (iv) A tree placement does not show that a contig is a single, uncontaminated element: a chimeric contig carrying one archaeal ribosomal operon could still place here.
"""
        N["R3_STATUS"] = "done: consistent, not proven"
        N["R3_LOG"] = (f"Supermatrix of {r3['n_taxa']} taxa x {r3['n_columns']} columns ({r3['n_families_used']} ribosomal-protein families); the 4 clade sequences form one clade, UFBoot {N['r3_clade_ufboot']}, with no other taxon inside, but they are also the four longest branches in the tree. "
                       f"Markers per sequence: {N['r3_markers']}. All three accessions are listed among the page's relatives. Caveats: long branches, single-model tree, {N['r3_erz925373_fam']} markers in ERZ925373, no purity check.")
        N["R3_CLAIM"] = ("membership of the three contigs is consistent with an independent ribosomal-protein tree (UFBoot " + N["r3_clade_ufboot"] + ") and with the page's own list, but not demonstrated (long-branch artefact not excluded, single model, no purity check).")
        N["R3_SHORT"] = (f"The three contigs were checked on a ribosomal-protein tree ({r3['n_taxa']} taxa, {r3['n_columns']} columns): the four sequences form one clade (UFBoot {N['r3_clade_ufboot']}). "
                         "This is consistent with membership but does not demonstrate it (the four are also the longest branches, so a long-branch artefact is not excluded; single-model tree; 8 markers in ERZ925373; no contig purity check).")
        N["R3_ASSESS"] = "consistent with an independent ribosomal-protein tree and with the page's own list of relatives, but not demonstrated (long-branch artefact not excluded, no purity check of the assemblies)"
    else:
        sec += f"""
**Result.** The four clade sequences do not form a clade separate from all other taxa (smallest clade containing them has {sm['n_tips']} tips, including {', '.join(sm['non_clade_tips'])}). Membership of the contigs is therefore **not demonstrated** by this tree.
"""
        N["R3_STATUS"] = "done: membership not demonstrated"
        N["R3_LOG"] = f"Tree of {r3['n_taxa']} taxa; the smallest clade containing the four sequences has {sm['n_tips']} tips including non-clade taxa {', '.join(sm['non_clade_tips'])}."
        N["R3_CLAIM"] = "membership of the three contigs is not demonstrated."
        N["R3_SHORT"] = "The ribosomal-protein tree did not separate the four sequences from other taxa; clade membership of the contigs is not demonstrated."
        N["R3_ASSESS"] = "not demonstrated"
    N["R3_SECTION"] = sec
