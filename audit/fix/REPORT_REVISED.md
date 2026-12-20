# Independent computational check of Claude Conjecture #199, revised after audit

**Code and data archive:** doi:[10.5281/zenodo.25463002](https://doi.org/10.5281/zenodo.25463002) (GitHub repository `kamenlevi/claude-conjecture-199`, archived on Zenodo). **Preprint:** doi:[10.5281/zenodo.25463413](https://doi.org/10.5281/zenodo.25463413) (Zenodo).

**Conjecture** (https://conjectures.claude.com/genome-gazing/199): *Sukunaarchaeum* and most known relatives may read the glutamine codon CAG mainly as glutamate.

**Assessment: the alignment evidence is consistent with CAG being read mainly as glutamate in this lineage (supported at the level of codon meaning inferred from protein alignments); that CAG is translated as glutamate, and the mechanism, are untested.**
This is an independent re-analysis of the conjecture page's central alignment signal: it uses the same published genome (AP040136) and contigs selected from the page's own ENA analyses (their identity with the page's contigs cannot be confirmed), a different reference-protein set and independently written code, so it is not a replication on new data. It finds CAG at conserved glutamate sites, not at conserved glutamine sites, while CAA behaves as glutamine.

The claim that does not depend on any assumption about the metagenome contigs is the one for the published genome AP040136 alone (22 E / 2 Q for CAG against 14 E / 71 Q for CAA at T80; one-sided gene-stratified exact p = 1.3e-6 (T80), 2.3e-4 (T90), 8.1e-4 (T100); the worst case after removing any three informative ORFs is 0.0021, 0.017 and 0.044; the T80 result holds in every variant, the T100 result is marginal).

Three contigs show the same direction; their membership in the clade is consistent with an independent ribosomal-protein tree and with the page's own list of relatives, but not demonstrated (long-branch artefact not excluded, no purity check of the assemblies).

The work adds 6 complete endosymbiont genomes under 250 kb that the page does not use (0 of them are on its control list; genetic code corrected), a site-level re-analysis of the page's own control genomes restricted to low GC (8 of the 12 controls with GC at or below the clade's maximum are on the page's list, and the page itself reports four A+T-rich controls), gene-level statistics and an explicit anti-drift expectation. The page's own ten-relative result is not re-tested here: the evidence is AP040136 plus three contigs of unconfirmed membership.

As the page itself notes, alignments alone do not show that CAG is translated as glutamate, and this analysis does not either (section 10 names the experiment that would); it does not test the tRNA/GatDE mechanism.

> This file supersedes the first-pass `REPORT.md`, which is kept unchanged in `original_antigravity_superseded/`. Claims withdrawn or reworded here are listed in the section "Withdrawn and reworded claims". Every data-derived number below is written by a script in `audit/fix/scripts/` (see `FIX_LOG.md` and `numbers_used.json`); text typed by hand is limited to method constants (60 aa, 28% identity, E <= 1e-5), quotations of the page and of the original report, and a few counts restated in prose from those tables.

## 1. Core result: CAG versus CAA at conserved Glu/Gln sites

Method (same as the page's masked-alignment approach): open reading frames of at least 60 aa are extracted from each sequence; every CAG and CAA codon is replaced by X before DIAMOND (ultra-sensitive, E <= 1e-5) alignment to 32,402 reviewed Swiss-Prot proteins (all reviewed archaeal entries plus six model bacteria); hits need at least 28% identity over at least half of the shorter sequence, and homologs are counted once per organism. A site is *conserved* if its aligned homologs agree as stated below, and it is scored E or Q by the homologs' consensus residue. Because the codon is masked, the call cannot depend on what CAG or CAA encodes. The three thresholds are shown side by side; T80 follows the page's own 80%-agreement convention (the page requires at least three homologs and 80% agreement for its relatives' phmmer search and ten reference genomes and 80% agreement for its *Sukunaarchaeum* DIAMOND test); T100 is the stricter tier the original report headlined. T90 and T100 are stricter tiers added by the original analysis. All three are reported. The page's own *Sukunaarchaeum* test used ten reference genomes and 80% agreement; the page labels it unblinded and says it had preset criteria and followed an inspection of 14 sites. Applying that criterion here as an approximation (a different reference set and per-organism counting, so it does not reproduce the page's 29 of 47 sites), AP040136 gives CAG 9 E / 0 Q against CAA 12 E / 40 Q (two-sided Fisher p = 1.7e-5). This analysis used 32,402 reviewed Swiss-Prot proteins and six model bacteria; the page used 35,368 proteins and ten model bacterial strains.

### 1a. The claim: the published genome AP040136 alone

The tests below use the published genome AP040136 alone and, separately, the three metagenome contigs alone (their clade membership is not demonstrated, section 7). The AP040136 rows are the claim; the pooled four-sequence results in 1b add power but depend on the contigs.

| Sequences | Threshold | CAG E / Q | CAA E / Q | OR (pooled) | p, pooled (two-sided) | p, gene-stratified exact, one-sided (informative clusters of all clusters) | OR 95% CI, gene bootstrap (0.5 added) |
|---|---|---|---|---|---|---|---|
| AP040136 genome alone | T80 | 22 E / 2 Q | 14 E / 71 Q | 55.8 | 1.2e-11 | 1.3e-6 (13 of 36) | 14-360 |
| AP040136 genome alone | T90 | 14 E / 1 Q | 9 E / 53 Q | 82.4 | 1.3e-8 | 2.3e-4 (10 of 29) | 15-387 |
| AP040136 genome alone | T100 | 13 E / 1 Q | 6 E / 45 Q | 97.5 | 2.1e-8 | 8.1e-4 (9 of 26) | 17-496 |
| 3 metagenome contigs alone | T80 | 23 E / 1 Q | 19 E / 111 Q | 134.4 | 6.5e-15 | 9.7e-10 (12 of 52) | 27-454 |
| 3 metagenome contigs alone | T90 | 16 E / 1 Q | 9 E / 84 Q | 149.3 | 4.5e-12 | 3.1e-7 (9 of 41) | 26-567 |
| 3 metagenome contigs alone | T100 | 12 E / 0 Q | 8 E / 66 Q | undefined (no CAG at Gln) | 8.2e-10 | 2.2e-5 (7 of 37) | 71-530 |

For AP040136 alone the Glu share of CAG at E/Q sites is 91.7% against 16.5% for CAA at T80. At T100 only 9 of AP040136's 26 gene clusters carry both codons and both residues, so the exact test there has little room (p = 8.1e-4) and its odds-ratio interval (17-496) is wide; the T80 result (13 informative clusters) is the better-powered statement. The contigs alone give the same direction at every threshold. The conclusion therefore does not hinge on the contigs, and the statements that do hinge on them (the pooled results in 1b and the per-sequence rows) are labelled as pooled.

**ORF-level dependence in the AP040136-only test.** For AP040136 each gene cluster is a single ORF, so dependence between sites inside an ORF is not removed by stratification. Three variants of the same exact test (`results/r8_ap040136_orf_sensitivity.tsv`): (i) leave out each ORF in turn and report the largest p: 1.3e-4 at T80 (most influential ORF `22_172133_174221_p`), 0.0012 at T90 and 0.0034 at T100 (ORF `63_131791_132832_m`); (ii) the worst case over every removal of three informative ORFs (490 fits over the three tiers, exhaustive, no tie-breaking): 0.0021, 0.017, 0.044; (iii) count neighbouring sites (same codon, same call, within 10 residues of the previous one) once: 9.0e-6, 4.5e-4, 0.0012 (CAG 21 E / 2 Q; CAA 14 E / 62 Q at T80). The result at T80 holds in every variant (worst case 0.0021, about three orders of magnitude above the reported 1.3e-6); at T90 the worst case is 0.017, and at T100 it is 0.044, so the T100 result is marginal and should not be quoted as 8.1e-4 without this qualification. For the claim-carrying analysis, quote: one-sided gene-stratified exact p = 1.3e-6 (T80), 2.3e-4 (T90), 8.1e-4 (T100); the worst case after removing any three informative ORFs is 0.0021, 0.017 and 0.044.

### 1b. Four sequences pooled

| Threshold | Site rule | CAG E / Q | CAA E / Q | OR (pooled) | p, pooled sites (assumes independent sites) | p, ortholog-collapsed sites | p, gene-stratified exact (one-sided) | OR 95% CI, gene bootstrap | gene clusters with sites |
|---|---|---|---|---|---|---|---|---|---|
| T80 | at least 3 homologs, at least 80% agreement | 45 / 3 | 33 / 182 | 82.7 | 9.6e-26 | 1.4e-19 | 1.0e-16 | 29-514 | 61 |
| T90 | at least 5 homologs, at least 90% agreement | 30 / 2 | 18 / 137 | 114.2 | 6.2e-20 | 1.1e-15 | 3.1e-12 | 34-590 | 49 |
| T100 | at least 5 homologs, 100% agreement | 25 / 1 | 14 / 111 | 198.2 | 1.5e-17 | 4.7e-14 | 9.1e-10 | 50-604 | 44 |

Notes on the table: the pooled and ortholog-collapsed p-values are two-sided Fisher exact tests; the gene-stratified p-value is one-sided (CAG at Glu more often than CAA) and uses only the clusters that contain both codons and both residues (20 of 61 at T80, 18 of 49 at T90, 15 of 44 at T100). The bootstrap interval is for the odds ratio with 0.5 added to each cell (point estimate 130.7 at T100, 70.8 at T80), not for the uncorrected pooled OR shown in the table.

* At T100, CAG sits at Glu at 25 sites and at Gln at 1 site; CAA sits at Gln at 111 sites and Glu at 14. Of the 33 CAG codons at 100%-invariant sites, 25 (75.8%) are at Glu sites and 7 are at sites whose conserved residue is neither E nor Q. Among E/Q sites the Glu share is 96.2% (the quantity plotted in Fig. 1A; the original figure and text used different denominators without saying so). CAA's Glu share is 11.2%.
* **Site-level p-values assume independent sites, which they are not** (sites share genes, and orthologous sites recur in several clade sequences). The pooled-site Fisher p-value recomputes to 1.5e-17 at T100; the 2.6e-14 printed in the original report does not reproduce. The primary statistics are the gene-stratified exact test (labels exchangeable within each gene cluster; clusters are the ortholog families of the clade, or single ORFs) and the gene-cluster bootstrap. At T100 the stratified exact p is 9.1e-10 and the odds ratio's bootstrap 95% CI is 50-604; none of 10,000 resamples had an odds ratio at or below 1 (share 0.0000). Counting each orthologous site once changes the CAG counts to 24 E / 1 Q and the CAA counts to 14 E / 77 Q (p = 4.7e-14).
* Per sequence (T100):

| Sequence | Length (kb) | GC | T100 CAG E / Q | T100 CAA E / Q | Fisher p | T80 CAG E / Q |
|---|---|---|---|---|---|---|
| AP040136 (published genome) | 238.0 | 29.0% | 13 / 1 | 6 / 45 | 2.1e-8 | 22 / 2 |
| ERZ28654971 contig (TARA scaffold_5) | 160.5 | 33.8% | 8 / 0 | 4 / 31 | 3.4e-6 | 17 / 1 |
| ERZ21818090 contig (NODE_4) | 116.7 | 22.7% | 2 / 0 | 3 / 33 | 0.014 | 3 / 0 |
| ERZ925373 contig (k127_89846) | 58.5 | 33.4% | 2 / 0 | 1 / 2 | 0.40 | 3 / 0 |

  The direction (CAG at Glu, not Gln) is the same in all four sequences, although for ERZ21818090 and ERZ925373 it rests on 2 and 2 CAG sites with no Q, and the Fisher p-value is below 0.05 (unadjusted) in 3 of them (ERZ21818090, p = 0.014, is 0.057 after Bonferroni over the four sequences); the contig ERZ925373 carries only 2 informative CAG sites and is uninformative (p = 0.40). Leaving out any one sequence leaves the pooled Fisher p between 1.3e-16 and 8.2e-10; AP040136 alone gives p = 2.1e-8. The conjecture page found CAG at Glu at 29 of 47 conserved sites in *Sukunaarchaeum* and at Gln at 1 (and 163 of 284 versus 6 across its ten relatives): this is an independent re-analysis of that result (same genome; contigs not confirmed to be the page's) with the same kind of test, not a new finding.

### What residue does CAG sit at, other than E or Q?

A conserved-site assay counts CAG at Gln-conserved sites only if CAG is read as Gln; the assay could also show that CAG sits at neither E nor Q. At T100 the clade's CAG sites carry these conserved residues: E 25, G 2, Q 1, P 1, A 1, V 1, L 1, Y 1 (CAA: Q 111, E 14, R 5, G 4, and others). The share of CAG sites whose conserved residue is neither E nor Q is 7 of 33 (21.2%) at T100 and 45 of 93 (48.4%) at T80, against 37 of 162 (22.8%) and 134 of 349 (38.4%) for CAA in the same sequences (and 168 of 2137 (7.9%) for CAG in the 20 control genomes at T100). The clade's CAG and CAA sites both carry more non-E/Q conserved residues than the controls' (compare the clade's CAA figure with 194 of 2946 (6.6%) for control CAA at T100); the cause was not investigated. Between CAG and CAA the non-E/Q share does not differ significantly (two-sided Fisher p = 1.00 at T100; p = 0.10 at T80, where the difference is 10 percentage points). At T80 the CAG sites that are neither E nor Q are spread over 16 residues (largest: D 8, G 8, P 7). Comparing each non-E/Q residue's share between CAG and CAA sites (17 comparisons at T80, uncorrected): one residue differs at p < 0.05, D (8/93 vs 9/349, p = 0.013), which does not survive correction for 17 residues, and none does at T100 (16 comparisons). Asp is chemically close to Glu, so a slight excess of Asp at CAG sites would not contradict a Glu-like reading, but the data neither show nor exclude one; the evidence here is for CAG at Glu, not at any other residue. Full counts: `results/r8_residue_breakdown.tsv`.

![Figure 1 (revised)](figures/Fig1_revised.png)

**Figure 1 (revised; supersedes the original Fig. 1).** A: Glu share E/(E+Q) of CAG and CAA at 100%-invariant sites, with E/(E+Q) site counts printed on the bars (95% CI from resampling ORFs or gene clusters). B: clade-internal co-alignment (descriptive; computed from `results/r6_exchange_descriptive.json`, not typed in). C: CAG Glu share at T80 against sequence length, with the three metagenome contigs marked as contigs and the controls separated into endosymbionts, archaea and bacteria; genomes with fewer than 3 E/Q sites at T80 are not drawn (GCA_000147015.1 (0 E / 2 Q)). Panel A shows T100, the strictest tier (T80 is in section 1a and panel C); its first group, AP040136 alone, is the claim-carrying analysis and the second group pools the four sequences.

### Anti-drift expectation

If CAG still meant Gln in these sequences, it should occupy Gln-invariant sites in proportion to its genome-wide share of the CAG+CAA codon pair. Using each sequence's own share and the number of Q-called sites:

| Tier | Group | Genomes | Q-called sites | CAG observed at Q sites | CAG expected if CAG = Gln | observed / expected | P(observed or fewer) |
|---|---|---|---|---|---|---|---|
| T80 | Sukunaarchaeum clade | 4 | 185 | 3 | 47.8 | 0.06 | 2.4e-20 |
| T80 | 6 endosymbionts | 6 | 837 | 172 | 165.0 | 1.04 | 0.81 |
| T80 | 9 archaea | 9 | 5468 | 2479 | 2221.4 | 1.12 | 1.00 |
| T80 | 5 bacteria (labelled archaeal/DPANN) | 5 | 2614 | 1086 | 892.5 | 1.22 | 1.00 |
| T90 | Sukunaarchaeum clade | 4 | 139 | 2 | 36.0 | 0.06 | 6.5e-16 |
| T90 | 6 endosymbionts | 6 | 543 | 110 | 105.2 | 1.05 | 0.78 |
| T90 | 9 archaea | 9 | 3757 | 1727 | 1529.4 | 1.13 | 1.00 |
| T90 | 5 bacteria (labelled archaeal/DPANN) | 5 | 1582 | 658 | 536.7 | 1.23 | 1.00 |
| T100 | Sukunaarchaeum clade | 4 | 112 | 1 | 29.1 | 0.03 | 6.1e-14 |
| T100 | 6 endosymbionts | 6 | 486 | 98 | 93.9 | 1.04 | 0.76 |
| T100 | 9 archaea | 9 | 2726 | 1239 | 1104.0 | 1.12 | 1.00 |
| T100 | 5 bacteria (labelled archaeal/DPANN) | 5 | 1387 | 572 | 464.1 | 1.23 | 1.00 |

At T100 about 29.1 CAG codons are expected at the 112 Q-called clade sites; 1 is observed (Poisson-binomial tail p = 6.1e-14). At T80, 47.8 are expected and 3 observed (p = 2.4e-20). The same calculation is calibrated by the control genomes, where observed/expected is 1.04 to 1.23 (T100), i.e. in controls the model, if anything, under-predicts CAG at Gln sites, which makes the clade test conservative. The depletion is what is expected if CAG is read as Glu (a CAG at a Gln site would then be a missense change) and is not expected if CAG is read as Gln; a drift account has to explain why CAG, but not CAA, is missing from Gln-conserved sites. This is the quantity the data constrain most directly, and it does not depend on the exchange counts discussed in section 5. It is an expectation, not a proof: it assumes that genome-wide CAG/(CAG+CAA) usage is a fair expectation for Gln sites. **It uses the same CAG-at-Gln sites as the core test** (1 of 112 Q-called sites at T100) and replaces the CAA comparison by an a priori expectation, so it is a second view of one observation, not independent evidence, and its site-level p-values treat sites as independent.

*Robustness of this check.* The p-values above count sites as independent. Two checks do not: (i) collapsing the clade's sites to alignment columns (a column counts as CAG if any clade sequence has CAG at a Gln-called site there) gives, at T100, 1 observed against 26.4 expected at 77 alignment columns in 38 gene clusters (p = 7.0e-14), and at T80, 3 observed against 43.0 expected at 123 alignment columns in 52 gene clusters (p = 3.6e-20); (ii) each clade sequence on its own: AP040136 1 observed against 10.3 expected at 46 Q-called sites (p = 1.2e-4); ERZ21818090 0 observed against 7.1 expected at 33 Q-called sites (p = 3.6e-4); ERZ28654971 0 observed against 11.0 expected at 31 Q-called sites (p = 1.3e-6) (ERZ925373 has too few sites). The control genomes give an empirical spread of the observed/expected ratio: across the 20 controls with at least 30 Q-called sites it runs from 0.35 to 1.59 at T100 (0.42 to 1.53 at T80). The lowest control (GCA_000147015.1, an AT-rich endosymbiont) has 1 observed against 2.9 expected at 115 Q-called sites, so its low ratio is a small-count effect; the highest per-sequence ratio in the clade is 0.10 at T100. Per-genome values are in `results/r8_antidrift_per_genome.tsv`.

## 2. Controls, with the genetic code corrected

**Genetic code.** *Nasuia* and *Zinderia* read UGA as Trp (code 4) but were run with the standard code in the original analysis; only *Hodgkinia* had been run with code 4. They were rerun with code 4 (`audit/fix/scripts/r1_rerun_persite.py`, which imports the original ORF extractor and keeps its filters). The table gives the code used and the supporting evidence available: for *Nasuia* the NCBI annotation (transl_table=4) and a Trp top homolog at most UGA sites are good evidence; for *Zinderia* the Trp top homolog at most UGA sites; the remaining rows are only consistent with the assigned code (small counts, or no GFF downloaded), and rest on prior knowledge:

| Endosymbiont | Code in original run | Code in rerun | NCBI GFF | UGA sites (>=3 homologs, code-4 run) whose top homolog residue is Trp |
|---|---|---|---|---|
| Candidatus Hodgkinia cicadicola | 4 | 4 | no GFF downloaded | 18 of 79 |
| Candidatus Zinderia insecticola | 11 | 4 | no GFF downloaded | 156 of 223 |
| Candidatus Carsonella ruddii | 11 | 11 | NCBI GFF transl_table=11 on 182 CDS | 1 of 2 |
| Candidatus Sulcia muelleri | 11 | 11 | NCBI GFF transl_table=11 on 223 CDS | 0 of 1 |
| Candidatus Tremblaya princeps | 11 | 11 | NCBI GFF transl_table=11 on 179 CDS | 0 of 1 |
| Candidatus Nasuia deltocephalinicola | 11 | 4 | NCBI GFF transl_table=4 on 138 CDS | 42 of 67 |

22 of 24 genomes reproduce `results/02_codon_meaning_all_genomes.tsv` exactly in all 56 columns; the exceptions are GCA_000147015.1, GCF_000442605.1, i.e. the two genomes whose code was corrected. The effect on the pooled six endosymbionts at T100 is small: CAG 5 E / 97 Q before, 5 E / 98 Q after; CAA 8 E / 341 Q before, 11 E / 388 Q after. The correction costs sensitivity, not direction.

**Overlap with the page's controls.** 14 of the 14 genomes labelled archaeal/DPANN here are on the conjecture page's control list (accession search in the locally retained copy of the page; see `audit/fix/results/conjecture_page_199_provenance.md`); 0 of the 6 endosymbionts are. The page also reports four A+T-rich control archaea (CAG score -0.06 on its Gln-Glu scale) and 40 small-genome archaea. The controls in this section therefore mostly re-test the page's own at site level, with the DIAMOND masked-alignment assay instead of the page's Pfam scale; what is new is the endosymbiont genomes and the GC-restricted summary.

**Control groups** (counts are sites called E or Q; 95% CI from resampling gene clusters, i.e. ortholog families or single ORFs, for the clade rows and ORFs for the control groups):

*T100 (100%-invariant sites)*

| Group | CAG | CAA |
|---|---|---|
| Sukunaarchaeum clade (4 sequences) | 25 E / 1 Q (96.2%; CI 88.0%-100.0%) | 14 E / 111 Q (11.2%; CI 6.4%-17.1%) |
| Endosymbionts, AT-rich (GC < 30%): Nasuia, Zinderia, Carsonella, Sulcia | 0 E / 16 Q (0.0%; CI 0.0%-0.0%) | 10 E / 364 Q (2.7%; CI 1.2%-4.4%) |
| Endosymbionts, GC-rich: Hodgkinia, Tremblaya | 5 E / 82 Q (5.7%; CI 1.3%-10.8%) | 1 E / 24 Q (4.0%; CI 0.0%-11.5%) |
| Endosymbionts, all 6 | 5 E / 98 Q (4.9%; CI 1.0%-9.2%) | 11 E / 388 Q (2.8%; CI 1.3%-4.4%) |
| Archaeal controls (9 archaea) | 38 E / 1239 Q (3.0%; CI 2.1%-4.0%) | 30 E / 1487 Q (2.0%; CI 1.3%-2.8%) |
| Bacterial controls from the 'archaeal/DPANN' set (5 bacteria) | 17 E / 572 Q (2.9%; CI 1.5%-4.5%) | 21 E / 815 Q (2.5%; CI 1.5%-3.7%) |
| All 14 genomes labelled 'archaeal/DPANN' | 55 E / 1811 Q (2.9%; CI 2.2%-3.8%) | 51 E / 2302 Q (2.2%; CI 1.6%-2.8%) |

*T80 (at least 3 homologs, at least 80% agreement)*

| Group | CAG | CAA |
|---|---|---|
| Sukunaarchaeum clade (4 sequences) | 45 E / 3 Q (93.8%; CI 85.7%-100.0%) | 33 E / 182 Q (15.3%; CI 10.5%-20.3%) |
| Endosymbionts, AT-rich (GC < 30%): Nasuia, Zinderia, Carsonella, Sulcia | 3 E / 28 Q (9.7%; CI 0.0%-21.9%) | 44 E / 623 Q (6.6%; CI 4.7%-8.7%) |
| Endosymbionts, GC-rich: Hodgkinia, Tremblaya | 11 E / 144 Q (7.1%; CI 3.5%-11.6%) | 3 E / 42 Q (6.7%; CI 0.0%-14.3%) |
| Endosymbionts, all 6 | 14 E / 172 Q (7.5%; CI 4.1%-11.6%) | 47 E / 665 Q (6.6%; CI 4.8%-8.6%) |
| Archaeal controls (9 archaea) | 198 E / 2479 Q (7.4%; CI 6.4%-8.5%) | 192 E / 2989 Q (6.0%; CI 5.2%-6.9%) |
| Bacterial controls from the 'archaeal/DPANN' set (5 bacteria) | 109 E / 1086 Q (9.1%; CI 7.5%-10.8%) | 157 E / 1528 Q (9.3%; CI 7.9%-10.8%) |
| All 14 genomes labelled 'archaeal/DPANN' | 307 E / 3565 Q (7.9%; CI 7.1%-8.8%) | 349 E / 4517 Q (7.2%; CI 6.4%-8.0%) |

* No control group approaches the clade's CAG Glu share. The clade's CAA is also at Glu more often than the controls' CAA (11.2% against 2.0% to 4.0% at T100; 15.3% against 6.0% to 9.3% at T80), and it has more sites whose conserved residue is neither E nor Q (section 1), so the clade's alignments have a higher noise floor and the clade-versus-control contrast is partly confounded by it. The within-clade CAG-versus-CAA contrast is not. The six endosymbionts are bacteria; they test whether small genome size biases the *method* toward Glu (it does not, with the sample sizes below), not the archaeal tRNA/GatDE mechanism.
* The AT-rich endosymbionts are the relevant comparison for the clade's low GC (clade sequences: 29.0% in AP040136, 33.8%, 22.7% and 33.4% in the contigs), but they supply only 0 E and 16 Q CAG sites at T100; most endosymbiont CAG sites (87) come from the GC-rich *Hodgkinia* and *Tremblaya*.
* **Low-GC controls.** The clade's GC is 22.7-33.8%. 12 of the 20 control genomes have a GC at or below the clade's maximum, spanning 13.5%-32.3% (the four AT-rich endosymbionts among them lie below the clade's minimum; GCA_000147015.1, GCF_000010365.1, GCF_000442605.1, GCF_000017525.1, GCA_002438785.1, GCF_000017185.1, GCA_002399785.1, GCF_003550015.1, GCF_000016525.1, GCF_000091665.1, GCA_000008085.1, GCA_018829335.1; 5 archaea). Pooled, CAG sits at Glu in 111 E / 1705 Q at T80 (6.1%) and 18 E / 879 Q at T100 (2.0%), with CAA at 303 E / 4061 Q (T80) and 50 E / 2137 Q (T100). The highest CAG Glu share of any single control genome at T80 is 22.2% (2 of 9 sites, GCF_000010365.1). Across the 20 controls the CAG Glu share rises with GC (T100: Spearman rho 0.81, p = 1.7e-5, n = 20; T80: rho 0.37, p = 0.11), so a low-GC composition effect would predict *less*, not more, CAG at Glu sites. This is exploratory. Per-genome values: `results/r8_gc_matched_controls.tsv`.
* **Power of the AT-rich endosymbiont control.** The AT-rich endosymbionts supply too few CAG sites (line above) to carry this comparison alone; the low-GC control above, which includes archaea, is the one that bears weight.
* **Mislabelled set.** The original called 14 genomes "archaeal/DPANN controls". 9 are archaea and 5 are bacteria: GCA_002399785.1 (Bacillales UBA MAG); GCA_002404835.1 (Bacillales UBA MAG); GCA_002438785.1 (Bacillales UBA MAG); GCA_002483745.1 (Bacillales UBA MAG); GCF_003550015.1 (Anaeroplasma (Mollicutes)). The wording "14 archaeal/DPANN controls" is withdrawn; the table above separates them. Lineages are in `tables/control_annotation.tsv` with the FASTA header each assignment was read from.

## 3. Drift-ratio test and the GC3 claim

The original report said that Anthropic's drift ratio (CAG/GAG against CAA/GAA at conserved Glu sites) fires spuriously in 6/14 standard-code archaea (pooled 0.037 vs 0.016, p = 1.23e-23) because of GC3 asymmetry, explaining the page's 3/24 control false positives. That statement mixed thresholds and was never tested:

* The per-genome test (p < 0.01) fires in 6 of the 14 genomes at T90 and 7 at T80. At T90, 2 of the hits are bacteria (4 archaea); at T80, 3 are bacteria (4 archaea). The pooled ratios 0.037 versus 0.016 belong to T80 (0.037 vs 0.016, p = 1.2e-23); the T90 ratios are 0.021 vs 0.008 (p = 2.8e-12).
* **GC3 was tested (R7) and gives no evidence that it explains the drift-ratio hits** (a null correlation among 20 genomes has limited power). Across the 20 control genomes, the drift statistic is not correlated with GC3 (Spearman rho 0.15, p = 0.51 at T80; rho -0.02, p = 0.95 at T90; rho -0.06, p = 0.81 at T100). It does track each genome's CAG share of the CAG+CAA pair among the 14 labelled controls (rho 0.75, p = 0.002 at T80; 0.62, 0.018 at T100). On all 20 control genomes the same correlation is rho 0.45 (p = 0.049) at T80, 0.26 (0.259) at T90 and 0.18 (0.435) at T100. This is an exploratory observation made after the fact, not a tested explanation.
* The claim that this "explains Anthropic's 3/24" is withdrawn: the page's 3 of 24 false positives come from its own control set and procedure, which were not reproduced here, so nothing in this analysis bears on them.
* The drift ratio is therefore a descriptive statistic here, not a diagnostic of GC3; the absolute CAG Glu share (section 2) is the quantity that separates the clade from the controls.

## 4. tRNA identity elements (re-check of the page, rebuilt with tRNAscan-SE)

tRNAs were re-called in all 24 genomes with tRNAscan-SE 2.0.12 / Infernal 1.1.5 (archaeal model for archaea and the clade, bacterial model for bacteria; the clade sequences with the maximum-sensitivity setting). Sprinzl positions come from the Infernal structure (`scripts/r4_parse_trnas.py`); 60 of 67 Gln/Glu tRNA genes pass the register checks. The original Table S2 (custom parser) had 22 rows (16 archaeal controls, no endosymbionts), 4 of them with a mismatched (non-pairing) 1:72 position, a register error, and 1 with G:U, and **no AP040136 tRNA(CUG)**; it is superseded by `tables/TableS2_trna_gln_glu_tRNAscanSE.tsv`. Every Gln/Glu tRNA annotated in the NCBI GFF files (30) was recovered by the scan (30).

| Genomes | tRNA | genes (register OK) | 1:72 | 51:63 |
|---|---|---|---|---|
| Sukunaarchaeum clade / Archaea | tRNA-Gln(CUG) | 2 | G:C 2/2 | G:C 2/2 |
| Sukunaarchaeum clade / Archaea | tRNA-Gln(UUG) | 3 | A:U 3/3 | A:U 1/3, U:A 1/3, G:C 1/3 |
| Sukunaarchaeum clade / Archaea | tRNA-Glu(CUC) | 1 | G:C 1/1 | G:C 1/1 |
| Sukunaarchaeum clade / Archaea | tRNA-Glu(UUC) | 2 | G:C 1/2, G:U 1/2 | G:C 2/2 |
| control / Archaea | tRNA-Gln(CUG) | 6 | A:U 6/6 | C:G 4/6, G:C 2/6 |
| control / Archaea | tRNA-Gln(UUG) | 6 | A:U 6/6 | C:G 5/6, G:C 1/6 |
| control / Archaea | tRNA-Glu(CUC) | 2 | G:C 2/2 | G:C 2/2 |
| control / Archaea | tRNA-Glu(UUC) | 9 | G:C 9/9 | G:C 9/9 |
| control / Bacteria | tRNA-Gln(CUG) | 5 | U:A 4/5, A:U 1/5 | U:A 4/5, A:U 1/5 |
| control / Bacteria | tRNA-Gln(UUG) | 10 | U:A 6/10, A:U 4/10 | U:A 6/10, A:U 2/10, G:U 1/10, G:C 1/10 |
| control / Bacteria | tRNA-Glu(CUC) | 5 | G:U 3/5, G:C 2/5 | G:C 4/5, C:G 1/5 |
| control / Bacteria | tRNA-Glu(UUC) | 9 | G:C 5/9, G:U 4/9 | G:C 9/9 |

* **Clade tRNA(CUG):** 2 of 2 genes (AP040136, ERZ28654971) have G1:C72 and 2 of 2 have G51:C63; the 3 clade tRNA(UUG) genes keep A1:U72 in 3 of 3, but their 51:63 pairs are mixed (A:U 1/3, U:A 1/3, G:C 1/3), so the original statement that clade tRNA(UUG) has A51:U63, true for the one AP040136 gene it examined, does not generalise to the clade genes found here. The AP040136 tRNA(CUG) (72714-72786 (-)) is a low-scoring call (score 28.9, flagged "pseudo,IPD:-2.90", isotype model: Glu); it is included here. Quality flags: 3 of the 3 clade tRNA(UUG) calls are flagged pseudo, so "A1:U72 in 3 of 3" rests on three low-confidence calls; the clade tRNA(CUG) calls are: AP040136 tRNA(CUG): pseudo, isotype model Glu; ERZ28654971 tRNA(CUG): isotype model Gly; 4 of the 8 clade rows are pseudo-flagged against 0 of 59 control rows, and 4 of 8 clade rows have an isotype-model mismatch against 5 of 59 control rows (the ERZ28654971 tRNA-Glu(UUC) is one of them) (`tables/TableS2_trna_gln_glu_tRNAscanSE.tsv`).
* **This is not new.** The conjecture page already reports G1:C72 in *Sukunaarchaeum* and in all 14 such genes of its relatives (against A1:U72 in 5,970 of 6,040 CAG-reading tRNA genes in its archaeal survey), A1 retained in the CAA-reading tRNA, and G51:C63 in 13 of the 14 relative genes, a pair found in all 61 reference glutamate tRNAs and 15 of 64 glutamine tRNAs. The two clade genes found here (n = 2) replicate that at small scale. The earlier "confirming Follow-up #1" and "new discovery" labels are withdrawn: the page's Follow-up #1 asks whether the glutamate-like tRNA binds the archaeal elongation factor better, which sequence data cannot answer.
* **"8/8 = 100% C51:G63 in Gln tRNAs" is withdrawn.** In the rescanned archaeal controls tRNA-Gln has A1:U72 in 12 of 12 genes but G51:C63 in 3 of 12; tRNA-Glu has G51:C63 in 11 of 11. This is a similar proportion to the page's 15 of 64 survey genes.
* **Origin of the clade tRNA(CUG) is unresolved, as the page itself says** (its limitation: the CAG-reading tRNA could instead descend from a glutamate tRNA, which would not need to escape GatDE). What this analysis adds: The original anticodon-masked AU test used 22 tRNA entries and 90 alignment columns (only 17 distinct sequences: 5 entries are identical to another entry of the same genome over all shared unmasked columns, including AP040136 Glu(UUC) and Gln(UUG), each entered twice) and contained **one** clade tRNA(CUG) (ERZ28654971 only); the AP040136 tRNA(CUG) was missing from the set, as it was from the original Table S2. It compared two constrained trees (clade CUG inside the Gln group, or inside the Glu group) and rejected neither: p-AU 0.327 (Gln origin) and 0.452 (Glu origin). It was not rerun with the recovered AP040136 gene. The original D-arm observation (19-nt window, positions 8-26) is mixed when both clade genes are examined: the AP040136 tRNA(CUG) window matches its own tRNA(UUG) at 18/19 with Gln(TTG)@205840 (next best 15/19 with Cys(GCA)@37959), which is compatible with a Gln origin or with gene conversion between paralogs; the ERZ28654971 tRNA(CUG) window matches a **Glu** tRNA at 18/19 with Glu(TTC)@112484 (next best 15/19 with Leu(AAG)@55151) and its own tRNA(UUG) only at 14/19. The two clade genes point in opposite directions, so the D-arm cannot be read as "favoring a Gln ancestor" (wording of the original, withdrawn).

## 5. Clade-internal co-alignment (replaces the "decisive 66-ortholog exchange test")

The original report's exchange test has no script that writes its results file, and its observed/expected values were typed into `scripts/05_finalize_199.py`. Both the interpretation of that test as a refutation of drift and the O/E values are withdrawn. What can be stated is descriptive. `audit/fix/scripts/r6_exchange_descriptive.py` rebuilds the pair counts from the saved ortholog alignments (they match the original JSON exactly), adds a bootstrap over the 66 ortholog families, and measures how divergent the aligned sequences are.

* Counts of aligned codon pairs that differ: CAG with GAA 114, CAG with CAA 28, CAG with GAG 20, GAG with GAA 166, CAA with GAA 132, CAA with GAG 35 (CAG occurs in 746 differing pairs in all, with any partner codon; CAA in 1733; GAG in 952).
* Of the differing pairs involving CAG, 3.8% (95% CI 2.4%-5.0%) are with CAA, against 17.4% (95% CI 14.5%-20.6%) of GAG's pairs that are with GAA (odds ratio 0.19 (95% CI 0.11-0.28), 0.5 added to each cell, bootstrap over families); 18.0% (95% CI 14.1%-21.8%) of CAG's differing pairs are with a Glu codon against 9.6% (95% CI 8.4%-10.8%) for CAA (odds ratio 2.05 (95% CI 1.54-2.75)). 41 of the 66 families contribute a CAG-Glu pair and the intervals come from resampling families, so the result is not carried by one or two genes. This is a second, clade-internal view of the codon-meaning signal. It is not an independent refutation of drift.
* **Why it cannot be read as a mutational test.** The aligned sequences are only 31-35% identical to AP040136 over aligned residues, terminal branches are 0.88-1.58 substitutions per site, only 3 of 66 families contain all four sequences and the one internal branch has bootstrap support 66. At that distance aligned codons differ by many substitutions, so the pair counts reflect amino-acid meaning times codon usage, not one-step or two-step mutations. The original claims that 2-step CAG-GAA changes outnumber 1-step CAG-CAA changes 4.1-fold, and that mutational drift cannot make a 2-step change more frequent than a 1-step change, are withdrawn. The conjecture page counted exchanges only between sequences at least 80-85% identical and reports 32 CAG-to-CAA exchanges against 274 expected; that is the version of the exchange analysis with the right design, and it was not reproduced here.
* The pair-level Fisher p-value printed in the original (1.47e-20) treats every column of every family as independent and is not used; it also does not reproduce (recomputed from the same 2x2 table: 2.0e-20).
* "CAG's top-5 partners match GAG in exact rank order" is wrong: CAG's top five are GAA, AAA, AAT, GAT, TTA; GAG's are GAA, AAA, AAT, GAT, CAA (GAG's fifth, CAA, has 35 pairs; TTA is sixth). The ranking mostly follows codon frequency.
* The tree-based test that does exist (Fitch parsimony on the four-sequence tree, `scripts/03`) was not reported originally. In all 5 tests the CAG class shows 0 changes (99 to 599 opportunities depending on the test). Only test B, CAG<->CAA against GAG<->GAA, differs from its comparison class (one-sided p = 0.0012; 0.006 after Bonferroni over the 5 tests); 1 of 5 tests reach p < 0.05 unadjusted on their one-sided alternatives, and 1 on two-sided Fisher tests (the alternatives differ between tests, so the p = 1 values in tests A, C and D reflect the direction tested, not equality). A four-tip tree gives little power, so these are low-power tests; they were run in the original project but not reported:

| Fitch-parsimony test on the 4-sequence tree | changes / opportunities (first class) | changes / opportunities (second class) | alternative of the one-sided test | one-sided p | two-sided Fisher p |
|---|---|---|---|---|---|
| A: CAG<->GAG vs CAA<->GAA (pooled) | 0 / 214 | 9 / 1531 | first class has more changes | 1 | 0.61 |
| B: CAG<->CAA vs GAG<->GAA (pooled) | 0 / 599 | 16 / 1146 | first class has fewer changes | 0.00115 | 0.0022 |
| C: CAG->GAG vs CAA->GAA | 0 / 99 | 4 / 500 | first class has more changes | 1 | 1.00 |
| D: GAG->CAG vs GAA->CAA | 0 / 115 | 5 / 1031 | first class has more changes | 1 | 1.00 |
| E: CAG->CAA vs GAG->GAA | 0 / 99 | 1 / 115 | first class has fewer changes | 0.537 | 1.00 |

## 6. GatD / GatE

Pfam HMMs for the six domains of the archaeal GatDE (GatE: GatB_N, GAD, GatB_Yqey; GatD: GatD_N, Asparaginase, Asparaginase_C; fetched individually from InterPro; the original analysis did not run Pfam) were searched with hmmscan against the AP040136 GatD (344 aa) and GatE (527 aa), each domain judged against its own gathering threshold. The archaeal Swiss-Prot references serve as positive controls.

| AP040136 protein | Pfam domain | AP040136 result | archaeal Swiss-Prot references above GA |
|---|---|---|---|
| GatE | GatB_N | detected above GA: domain score 105.2 (GA 23.4), i-E 1.1e-33, 99% of the model | 15 of 15 |
| GatE | GAD | not detected (no hit at E <= 10) | 15 of 15 |
| GatE | GatB_Yqey | not detected (no hit at E <= 10) | 15 of 15 |
| GatD | GatD_N | not detected (no hit at E <= 10) | 14 of 15 |
| GatD | Asparaginase | detected above GA: domain score 88.7 (GA 22.5), i-E 1.1e-28, 89% of the model | 15 of 15 |
| GatD | Asparaginase_C | not detected (no hit at E <= 10) | 15 of 15 |

A profile built only from the archaeal GatE references (15 sequences) finds the catalytic part of AP040136 GatE (score 100, i-E 1.1e-32, model columns 12-263) and only a weak extra match further along (score 19, i-E 3.8e-8, model columns 416-453 of 632). The clade GatE fragment in ERZ28654971 (240 aa) matches GatB_N (score 76.4, i-E 6.5e-25); it is too short to contain the other domains.

* The catalytic cores are homologous: in *M. thermautotrophicus* numbering GatD residues 101, 177 and 178 are T, T and D; AP040136 has T, T and D (shared by 100%, 100% and 100% of the archaeal references), and the GatB_N and Asparaginase domains pass their Pfam thresholds.
* Four of the six reference domains are **not detected** at all (E <= 10): GAD, GatB_Yqey (GatE), GatD_N and Asparaginase_C (GatD). The conjecture page lists a limitation of the same kind (three GatDE domains undetected in the candidates); this analysis does not close it, and counts four undetected domains with a different set of models. The earlier statement that "all major structural domains are present, closed (diverged, not absent)" is withdrawn.
* The earlier "all domains present" statement rested on window "coverage" from a MAFFT local-pair *sequence* alignment against archaeal references (the original text calls it a structural alignment). Coverage there is the share of reference columns that have any aligned AP040136 residue; it is not evidence that a domain is present. Identity to the *M. thermautotrophicus* GatE in the same windows: cradle 29.0%, helical 8.7% (coverage 67.8%), tail 13.7% (coverage 76.0%); GatD N-terminal region 8.3%, core 20.3%. An identity of 8.7% is too low to count as evidence of homology (it was not compared with a shuffled-sequence null). Window boundaries were approximate.
* The label "Lys252" for a GatD catalytic site in the original scripts is wrong: residue 252 of the *M. thermautotrophicus* reference is V (AP040136 has T there; V is found in 87% of the archaeal references).

## 7. Is the clade membership of the contigs established?

**Selection rule used for the contigs (`scripts/01e`).** For each source assembly the contigs were ranked by the number of distinct AP040136 proteins they hit; a contig among the top five was kept if it hit at least 6 distinct AP040136 proteins, at a density of at least 0.5 per 10 kb, and was at most 350 kb long. That is a similarity filter, not a purity check: it does not show that a contig comes from the same organism or lineage as AP040136, and no assembly-level purity test (coverage, GC and tetranucleotide consistency, read mapping) was run. For the three source assemblies the script also read only a prefix of each file (ERZ28654971: first 8 MB, contigs of at least 25 kb; ERZ21818090: first 35 MB, contigs of at least 40 kb; ERZ925373: first 30 MB, contigs of at least 20 kb) and screened only contigs above a minimum length, so the search was not exhaustive. The contigs are single metagenome contigs, not genomes.

**Page check.** The page lists all three contig accessions (ERZ28654971, ERZ21818090, ERZ925373) among the sources of its relatives (accession level only; the page does not publish contig identifiers, so it cannot be confirmed that the contigs picked by the similarity filter are the same ones the page used). The page reports marker-tree support of 0.999 for its ten relatives, and describes their genomes as 12 metagenome contigs including at least two that form complete circles: that the relatives are contigs is the page's own description, not a finding here; what is added is that the three contigs used here cannot be matched to the page's, were selected by similarity, and have no purity check.

**Ribosomal-protein tree (new).** Ribosomal-protein families were found in every sequence with family-specific profile HMMs built from archaeal Swiss-Prot references (E <= 1e-5), aligned with MAFFT, trimmed of columns with more than half gaps and concatenated into a 35-taxon, 6751-column supermatrix from 44 families: the four clade sequences, the 9 archaeal control genomes and 22 archaeal reference organisms from Swiss-Prot. CAG and CAA codons were masked in the clade sequences before translation, so no codon-meaning assumption enters the tree. Markers per sequence: AP040136 28, ERZ28654971 13, ERZ21818090 26, ERZ925373 8; ERZ925373 contributes only 8 families (1184 aligned residues) against 28 families (4131 residues) for AP040136. IQ-TREE, LG+G4, 1,000 ultrafast bootstraps (UFBoot), one thread.

**Result.** The four clade sequences form a single clade with UFBoot 100 that contains none of the other 31 taxa. Inside it, AP040136, ERZ21818090 and ERZ925373 group together to the exclusion of ERZ28654971 (UFBoot 96); relationships inside the clade are not interpreted here (the sequences carry very different numbers of markers). This is consistent with the three contigs belonging to the same lineage as AP040136, and it is independent of the CAG signal.

**Why this is consistency and not proof.** (i) All four sequences sit on long branches (terminal branches 1.35-2.00 substitutions per site in this tree, against a median of 0.15 and a maximum of 0.79 for the other 31 taxa) and the tree uses a single site-homogeneous model (LG+G4), and the four clade sequences have the four longest terminal branches in the tree, so a long-branch attraction artefact (long branches grouping together whatever their origin) cannot be excluded and the bootstrap value should be read with that in mind; a site-heterogeneous model (for example C60 with a PMSF approximation) would be the usual check and was not run. (ii) ERZ925373 has 8 markers. (iii) The tree contains none of the page's other relatives (the page lists three NCBI relatives, GCA_041442895.1, GCA_041443065.1 and GCA_041447055.1, and GCA_041443045.1 as the possible sister genome; downloads of the first two were attempted and the zip files in `audit/downloads/ncbi_relatives/` are truncated and were not used; the other two were not attempted), so the placement of the clade relative to those relatives was not tested. (iv) A tree placement does not show that a contig is a single, uncontaminated element: a chimeric contig carrying one archaeal ribosomal operon could still place here.


## 8. Withdrawn and reworded claims

| Original wording | Status |
|---|---|
| "STRONGLY SUPPORTED / COMPUTATIONALLY PROVED (~99%)" | Withdrawn: no probability model exists. Replaced by the assessment at the top. |
| The 66-ortholog exchange test presented as decisive against drift ("decisive 66-ortholog intra-clade exchange test"), O/E = 3.24x vs 1.65x, the 1-step versus 2-step argument | Withdrawn (section 5). O/E values had no generating code. |
| "Closed (Drift Refuted)", "Closed (Artifact Refuted)", "Closed (Diverged, Not Absent)" | Withdrawn. |
| "Confirmed (New Discovery)", "confirming Follow-up #1", "8/8 = 100%" | Withdrawn (section 4): the page already reports the tRNA pairs; the elongation-factor question is not addressed. |
| "14 archaeal/DPANN controls" | 9 archaea plus 5 bacteria (section 2). |
| "6/14 standard-code archaea ... due to GC3 asymmetry ... explaining 3/24" | Withdrawn (section 3). |
| "Replicates individually in all 4 genomes" | Same direction in all four sequences; Fisher p < 0.05 unadjusted in 3 (ERZ21818090 does not survive Bonferroni over four); one is uninformative. |
| "4 purified clade genomes" | AP040136 is a genome; the others are single metagenome contigs of 160.5, 116.7 and 58.5 kb (section 7). |
| Pooled p = 2.6e-14 | Recomputes to 1.5e-17; gene-level p-values are the primary statistics. |
| "all major structural domains are present" in GatD/GatE, and "too sequence-diverged (14-29% identity)" as the reason for no Pfam hits | Withdrawn (section 6): Pfam run; four of six reference domains not detected; window identities 8.3% to 29.0%, helical 8.7%. |
| Residue 252 labelled "Lys252" in `scripts/04` and `05` | Residue 252 of the *M. thermautotrophicus* reference GatD is not Lys (section 6). |

## 9. Statistical tests performed and multiplicity

Counted from the result files (`results/tests_registry.tsv`, written by `scripts/r9_tests_registry.py`), this report contains 912 tests, intervals, sensitivity fits or threshold decisions in 20 families (584 of them are the ORF-level sensitivity fits of F2c, each fit counted once, so 328 excluding those; the 10,000 draws inside one bootstrap interval do not count; p-values of the original report and of the page that are only quoted are not counted):

| Family | Analysis | Role | tests | smallest p | largest p | largest p x tests |
|---|---|---|---|---|---|---|
| F1 | Core claim, 4 clade sequences: pooled Fisher, ortholog-collapsed Fisher, gene-stratified exact; 3 thresholds | confirmatory (pooled four sequences; the primary test is F2, AP040136 alone at T80) | 9 | 9.6e-26 | 9.1e-10 | 8.2e-9 |
| F2 | Core claim, AP040136 alone and 3 contigs alone: gene-stratified exact; 3 thresholds x 2 sets | confirmatory (primary test: AP040136 alone, gene-stratified exact at T80) | 6 | 9.7e-10 | 8.1e-4 | 0.0049 |
| F2b | Same subsets, pooled Fisher (two-sided) | supporting | 6 | 6.5e-15 | 2.1e-8 | 1.2e-7 |
| F2c | AP040136 alone, ORF-level sensitivity: leave-one-ORF-out fits, every removal of 3 informative ORFs, neighbouring-site collapse (per tier) | robustness of F2 (smallest and largest p are over the 9 per-tier summary values: worst leave-one-out, worst three-ORF removal, neighbour collapse; the other fits are counted but not listed) | 584 | 9.0e-6 | 0.044 | 1.00 |
| F3 | Core claim per clade sequence (Fisher): 4 sequences x 3 thresholds | descriptive (some sequences carry <=2 CAG sites) | 12 | 1.2e-11 | 0.40 | 1.00 |
| F4 | Leave-one-sequence-out (Fisher): 4 x 3 thresholds | robustness | 12 | 2.3e-24 | 8.2e-10 | 9.9e-9 |
| F5 | Anti-drift depletion, clade: per-site Poisson-binomial and ortholog-collapsed; 3 thresholds | confirmatory (the same CAG-at-Gln observation as F1/F2 against an a priori expectation; not independent evidence) | 6 | 2.4e-20 | 7.0e-14 | 4.2e-13 |
| F5b | Anti-drift per genome, 24 genomes x 3 thresholds (calibration) | descriptive calibration | 72 | 5.9e-9 | 1.00 | 1.00 |
| F5c | Anti-drift, control groups (endosymbionts, archaea, bacteria) x 3 thresholds, as printed in the report table | descriptive calibration | 9 | 0.76 | 1.00 | 1.00 |
| F6 | Drift-ratio per-genome tests (p<0.01), 20 control genomes x 3 thresholds | descriptive (original test, rerun) | 60 | - | - | - |
| F7 | Exploratory associations (GC3 or GC or CAG share vs drift ratio / CAG Glu share), all subsets and thresholds | exploratory, uncorrected | 29 | - | - | - |
| F8 | Fitch parsimony tests on the 4-sequence tree (one-sided and two-sided p reported for the same 5 tests) | descriptive, low power | 5 | 0.0012 | 1.00 | 1.00 |
| F9 | AU topology tests (tRNA origin), 2 constrained trees | descriptive | 2 | 0.33 | 0.45 | 0.90 |
| F10 | Glu-share intervals: control groups (7 groups x 2 thresholds x 2 codons) and AP040136 alone (2 thresholds x 2 codons) | descriptive intervals, no test | 32 | - | - | - |
| F11 | Exchange fractions / odds ratios with gene bootstrap intervals (6), and the pair-level Fisher p-value shown only to be marked invalid (1) | descriptive intervals, no valid test | 7 | - | - | - |
| F12 | Pfam domain decisions against gathering thresholds (clade GatD/GatE queries) | threshold decisions, no p-value test | 9 | - | - | - |
| F13 | Residue-level Fisher tests, CAG vs CAA sites (every residue incl. E and Q, T80 and T100) and 2 non-E/Q-share tests | exploratory, uncorrected | 39 | - | - | - |
| F14 | Gene-bootstrap odds-ratio intervals for the core tests (F1 3 tiers, F2 6 subset analyses) | descriptive intervals, no test | 9 | - | - | - |
| F15 | Pooled drift-ratio Fisher tests over the 14 labelled controls (3 thresholds) | descriptive (original test, rerun) | 3 | - | - | - |
| F16 | AP040136 alone under the page's own DIAMOND criterion (>=10 reference homologs, >=80% agreement): pooled Fisher | supporting | 1 | 1.7e-5 | 1.7e-5 | 1.7e-5 |

* **One primary hypothesis, one primary statistic.** The conjecture's core claim is a single directional statement: CAG sits at conserved Glu (rather than Gln) sites more often than CAA does. Its primary test is the gene-stratified exact test on the published genome AP040136 alone at T80 (p = 1.3e-6); the same test on the four pooled sequences (p = 1.0e-16) is the more powerful version that depends on the contigs. T90 and T100, the pooled and ortholog-collapsed Fisher tests, the contig-only analyses and the ORF-level variants are sensitivity analyses of the same hypothesis, not separate hypotheses.
* **Multiplicity.** The three confirmatory families (F1, F2, F5; 21 p-values) have a largest p-value of 8.1e-4; multiplied by all 21 (Bonferroni over the whole confirmatory set) it is 0.017, which is below 0.05. The worst-case ORF-level result at T100 for AP040136 alone (0.044) would not survive that correction; the report does not rely on it. Within families the largest p x n is 8.2e-9 (F1), 0.0049 (F2) and 4.2e-13 (F5).
* **Not corrected, and not to be read as findings:** the descriptive per-sequence and calibration families (F3, F4, F5b, F6) the 29 exploratory associations (F7), including the GC3, CAG-share and GC correlations reported above, and the 39 residue-level and non-E/Q tests (F13). F8 (Fitch) is corrected within its family in section 5.
* **How analyses were chosen.** The fix list (R1-R7) came from the audit review, which had seen the original results; R8, the AP040136-only analysis and this registry were added in response to a second review round. Choosing T80 as the primary tier was done in this revision, after all three tiers had been computed by the original analysis; it follows the page's convention. Because T80 has the smallest p-values, the choice favours the claim, so the report quotes the range over tiers and the worst ORF-level case: for AP040136 alone 1.3e-6 (T80), 2.3e-4 (T90), 8.1e-4 (T100); the worst case after removing any three informative ORFs is 0.0021, 0.017 and 0.044 (F2c, largest p 0.044); for the four pooled sequences the largest p over tiers is 9.1e-10 (F1). Every analysis script in `audit/fix/scripts/` has its results in this report or in `results/`; none was run and left out. Analyses declined for cost are named in section 10 (further limits).

## 10. The page's own limitations, and what this cannot settle

The conjecture page carries a Limitations paragraph in each of four sections (source, retrieval date, SHA-256 and the short quotations relied on: `audit/fix/results/conjecture_page_199_provenance.md`; the full saved copy is retained locally and not redistributed). Where this analysis agrees with one of them it is not a new finding; the table says what, if anything, is added.

| Page limitation (paraphrased) | What this analysis adds |
|---|---|
| Alignments alone do not show that CAG is translated as glutamate; drift was excluded in only five to nine of ten relatives, and the most favourable test gave false positives in 3 of 24 control genomes | Nothing on translation. On drift: an anti-drift expectation that does not use the exchange test (section 1), and a rerun of the drift-ratio test in controls (section 3); the page's own 3 of 24 was not reproduced. |
| Extreme genome reduction could still bias the method, because the lineage's complete genomes are smaller than any control | Six complete endosymbiont genomes under 250 kb (genetic code corrected) and low-GC controls show no excess of CAG at Glu (section 2). Five of the six endosymbionts are smaller than AP040136, but all are bacteria, and the AT-rich ones supply few sites, so the page's limitation stands for archaeal genomes. |
| Two partly blinded analyses detected the reassignment only after cutoffs were adjusted (page, Limitations); the *Sukunaarchaeum* test is labelled unblinded (page, main text) | This analysis is not blinded either: the page's result was known, all three tiers were computed before one was named primary (section 9), and AP040136 is the genome of the page's own unblinded test. |
| The CAG-reading tRNA could descend from a glutamate tRNA; two further bins have CAG at Glu without G1:C72 | Section 4: the anticodon-masked topology test (p-AU 0.327 for a Gln origin and 0.452 for a Glu origin) cannot decide, the D-arm points in opposite directions for the two clade genes, and the tRNA calls carry pseudo or isotype flags. |
| Homology alone does not show that GatDE is active or skips the CAG-reading tRNA; three GatDE domains went undetected in the candidates | Section 6: four of six reference domains are undetected in AP040136 with a different model set; the two catalytic domains pass. |

### What this cannot settle

Sequence alignment cannot show how a codon is translated. Everything in this report, however strong the pattern, is indirect evidence that is consistent with CAG being read as glutamate: it shows which residues homologous proteins have where CAG occurs, which a reassignment would produce, but which other processes specific to this lineage (a mutational or selective bias, misassembled contigs) could in principle also produce. Establishing that CAG is read as glutamate requires mass spectrometry of the actual proteins: identifying peptides from a *Sukunaarchaeum*-lineage protein in which a CAG-encoded position carries glutamate, with CAA-encoded positions in the same proteins carrying glutamine (the CAA-position control is what separates glutamate at CAG from glutamine-to-glutamate deamidation during sample handling). The lineage is uncultured, so "requires" here states what the evidence would have to be, not that the experiment is easy. Until that is done the defensible statement is that the sequence evidence is consistent with a reassignment, not that a reassignment occurs. The same applies to the proposed tRNA/GatDE mechanism, which would additionally need tRNA charging and amidation assays.

### Further limits of this analysis

* That the tRNA(CUG) identity changes or GatDE divergence cause the reassignment.
* Independence of the sites: gene-level tests reduce, but do not remove, dependence within gene families; there are four sequences, one of which is a complete published genome and three of which were selected for similarity to it, so they are not four independent observations of the reassignment.
* Purity and clade membership of the metagenome contigs (section 7); the narrowed claim (AP040136 alone) does not depend on this.
* A site-heterogeneous model (e.g. C60 with PMSF) for the ribosomal-protein tree, and a rerun of the anticodon-masked AU test with the recovered AP040136 tRNA(CUG), were not done (cost on a shared machine; sections 7 and 4 state what follows from that).
* The original `scripts/02` docstring says that CAG, CAA, GAG and GAA are masked; the code masks only CAG and CAA (checked in `extract_orfs_from_fna`), which is what the CAG-versus-CAA test requires. The docstring was not edited (original file).

## 11. Provenance, data and AI use

* **Sequences.** All sequences are public. The clade: the AP040136.1 genome and the contigs from ENA analyses ERZ28654971, ERZ21818090 and ERZ925373. Controls: the 20 genomes listed with accessions in `tables/TableS1_codon_meaning_rerun.tsv`. References: UniProt/Swiss-Prot reviewed archaeal entries plus six model bacteria and six Pfam HMMs from InterPro. The input files used are hashed in `logs/input_data_manifest_sha256.txt`; they were fetched by the original `scripts/01*.py`.
* **AI use.** The original pipeline and report were written by Google Antigravity (Gemini). Anthropic Claude (Claude Code) audited them in a screening review (`audit/SCREENING_REVIEW_199.md`) and then carried out the reruns and rewrote the analyses and text in `audit/fix/`, a separate Claude subagent recomputed the numbers (`logs/number_check_report.md`) and further subagents re-verified the revised files in three passes (`logs/verifier_pass2.md`, `verifier_pass3.md`, `verifier_pass4.md`); both are the same model family as the author of the revision, so they are checks by a separate instance, not by a different system. Both systems worked under the author's direction; the author is responsible for the content. No wet-lab work and no new sequencing were involved.

## 12. Reproducibility

New scripts and outputs are in `audit/fix/` (`scripts/`, `results/`, `tables/`, `figures/`); nothing in `scripts/`, `results/`, `tables/` or `figures/` of the original project was modified (hash manifests in `logs/`: `original_manifest_sha256.txt` at the first-pass locations and `original_manifest_sha256_archived.txt` after the first-pass `REPORT.md`, `ANTHROPIC_FEEDBACK.txt` and `figures/Fig1_*` were moved unchanged to `original_antigravity_superseded/`). Revised figure: `figures/Fig1_revised.png` (supersedes the original Fig. 1). Revised tables: `tables/TableS1_codon_meaning_rerun.tsv`, `TableS2_trna_gln_glu_tRNAscanSE.tsv`, `TableS3_core_tests_gene_level.tsv`, per-site table `results/r1_persite.tsv.gz`. Scripts take paths relative to the repository root and run in this order: `r0`, `r1`, `r1b`, `r2`, `r3`, `r3b`, `r4_run_trnascan.sh`, `r4_parse_trnas`, `r4b`, `r5`, `r6`, `r7`, `r8`, `r9`, `r10` (page facts; needs the locally retained copy of the conjecture page, which is not redistributed, and otherwise the committed `results/page_facts_199.json` is used), `fig1_revised`, `build_report`, `check_text`; `build_manuscript.sh` then builds `manuscript/manuscript.pdf` from this report (layout only). Software: DIAMOND 2.2.9, MAFFT 7.526, IQ-TREE 3.1.4 (single-core build), HMMER 3.4, Infernal 1.1.5, tRNAscan-SE 2.0.12, Python 3.14.7 with Biopython 1.89, SciPy 1.18.1, pandas 3.1.2, NumPy 2.5.5, matplotlib 3.11.2. Tools for R4 were built from source (Infernal 1.1.5, tRNAscan-SE 2.0.12; build commands in the repository `README.md`); compute was run at low priority (`nice -n 15`); thread counts are set in each script (tRNAscan-SE two threads, IQ-TREE one, DIAMOND per `--threads`).
