# Verifier pass 2: Conjecture #199 (independent, adversarial)

Scope: `audit/SCREENING_REVIEW_199.md` (the standard), then `audit/fix/REPORT_REVISED.md`, `ANTHROPIC_FEEDBACK_REVISED.txt`, `FIX_LOG.md`, templates, scripts, results, figure, and the root files `README.md`, `LICENSE`, `CITATION.cff`, `requirements.txt`, `AI_DISCLOSURE.md`, `SUBMISSION_CHECKLIST.md`.
Method: recomputation from stored data (pandas/scipy/Bio, `nice -n 15`, one thread; no diamond, iqtree or tRNAscan-SE). To test the build, I copied the project (minus `audit/downloads`, `audit/tools`) to a scratch directory and re-ran `build_report.py`, `check_text.py`, `r2`, `r6`, `r7`, `r8`, `r9` and `fig1_revised.py` there. Nothing in the project was changed except this file. `shasum -a 256 -c audit/fix/logs/original_manifest_sha256.txt`: 268/268 OK. `input_data_manifest_sha256.txt`: all OK. No file outside the manifest sits in the original directories except the six new root files.

## (i) Verdict: B

The science is now sound and honestly scoped. Every number I recomputed matches. The text and result files rebuild byte-identically from the stored per-site table: `REPORT_REVISED.md`, the feedback text, `FIX_LOG.md`, `README.md`, `numbers_used.json` and `TableS1/S3` all come out identical, and `check_text.py` passes. Controls, the anti-drift check, the gene-level tests and the AP040136-alone analysis are real. The assessment ("supported at the level of codon meaning inferred from protein alignments; mechanism untested", carried by AP040136 alone) is justified by the evidence shown.

It is not yet A, because four verifiable statements in the publishable text are wrong or self-contradictory. They are small, but a re-verifier would flag each one:
1. The headline p-value for the claim-carrying analysis is the best of three tiers, and the report's own rule says not to quote it.
2. The stated test count is false as written.
3. The README misquotes the conjecture page.
4. "Same sequences" contradicts section 7.

All four are text fixes, plus one small addition to `r8`. After they are made (and the same wording is applied to the feedback text), I would give A. I found no scientific defect that needs a new analysis.

## (ii) BLOCKING items (ranked by severity)

### B1. The headline p-value for the claim-carrying analysis is the favourable tier, against the report's own rule; pseudo-replication within ORFs is not shown
- **Where.** `REPORT_REVISED.md:6` (assessment): "AP040136 alone (22 E / 2 Q ... gene-stratified exact p = 1.3e-6)". Also `README.md:14` and `FIX_LOG.md` A1 (T80 only). The sidedness (one-sided) is not stated at these places.
- **The rule it breaks.** `REPORT_REVISED.md:253` says T80 was chosen as primary after all tiers were seen, that it "favours the claim", and that the largest p over tiers is "the safer figure to quote". That sentence is applied only to F1 (9.1e-10). For the analysis the assessment says carries the claim (AP040136 alone), the tiers give 1.3e-6 (T80), 2.3e-4 (T90) and **8.1e-4 (T100)** (`r8_subset_core_tests.tsv`). The headline shows only the best. The README pairs AP040136 at T80 (best) with the pooled four sequences at T100 (worst), which looks arbitrary.
- **Why it matters.** For AP040136 alone, each cluster is a single ORF, so ORF-internal dependence is not removed. I recomputed the same exact test with the stored per-site table:

  | Variant | T80 | T100 |
  |---|---|---|
  | As reported | 1.3e-6 | 8.1e-4 |
  | Worst leave-one-ORF-out | 1.3e-4 (drop ORF 22_172133_174221_p, which holds 5 of the 22 CAG-at-E sites) | 3.4e-3 |
  | Drop the 3 richest ORFs | 8.8e-4 | 0.017 |
  | Collapse same-codon, same-call sites within 10 aa | 9.0e-6 | 1.2e-3 |

  The conclusion survives every variant. The quoted number overstates robustness by 2 to 3 orders of magnitude. The report says in section 10 that "gene-level tests reduce but do not remove dependence", but never shows the size of the effect.
- **Smallest fix.** Add a leave-one-ORF-out p (and the run-collapsed p) for AP040136 to `r8_robustness.py` (about 15 lines). In the assessment, README row 1 and feedback item 1, quote the range "one-sided gene-stratified p between 1.3e-6 (T80) and 8.1e-4 (T100)", with the worst leave-one-ORF-out value. Say "one-sided". Optionally put the AP040136-alone table before the pooled table in section 1, since it is the claim.

### B2. "Counted from the result files, this report contains 262 tests, intervals or threshold decisions" is false as stated
- **Where.** `REPORT_REVISED.md:231`, repeated at `ANTHROPIC_FEEDBACK_REVISED.txt:21`, with the registry docstring "every statistical test or interval reported".
- **What is missing from the registry** (`r9_tests_registry.py`, `tests_registry.tsv`):
  - 37 residue-level Fisher tests (`r8_residue_tests.tsv`: 19 at T80, 18 at T100; the report cites "17 comparisons" and "p = 0.013 for D");
  - 2 CAG-vs-CAA non-E/Q Fisher tests (p = 0.10 and 1.00);
  - 9 core-test bootstrap CIs (F1 x 3 tiers, F2 x 6);
  - 2 pooled drift-ratio comparisons in section 3 (p = 1.2e-23 and 2.8e-12);
  - the 5 two-sided Fitch Fisher p-values printed in the section 5 table (arguably the same 5 tests).

  That is at least 50 omitted items, so the total is at least about 312.
- **Does it change the conclusion?** No. The Bonferroni arithmetic is right: the largest of the 21 confirmatory p-values is 8.1e-4 and x21 = 0.0170. F1: 9.08e-10 x 9 = 8.2e-9, F2: 8.1e-4 x 6 = 4.9e-3, F5: 7.0e-14 x 6 = 4.2e-13. The family structure is defensible but conservative, because F1 counts 9 redundant analyses of one hypothesis. The problem is the "every test is counted" claim.
- **Smallest fix.** Either add the families above (residue tests, bootstrap CIs, section 3 pooled tests) to `r9` and regenerate the totals, or reword both places to "at least 262 p-values and decisions in the families listed; residue-level, non-E/Q and bootstrap-interval items are not counted".

### B3. README misquotes the conjecture page
- **Where.** `README.md:4` (template line 4): `*"Sukunaarchaeum and relatives read glutamine codon CAG as glutamate"*`, presented as the page title.
- **Evidence.** The snapshot `<title>` is "Some archaea with extremely small genomes may translate the glutamine codon CAG mainly as glutamate". The string in the README is not in the snapshot. The original `REPORT.md` quoted the page correctly. The page's wording is hedged ("may", "mainly"), and the README drops the hedge. The H1 and `CITATION.cff` title phrase it as a question, which is fine.
- **Smallest fix.** Replace the quotation with the snapshot title.

### B4. "Same sequences" contradicts section 7
- **Where.** `REPORT_REVISED.md:6`, `:33` ("on the same sequences"), `README.md:10`, `ANTHROPIC_FEEDBACK_REVISED.txt:5` ("the page's own sequences"), `FIX_LOG.md:40` (A2).
- **The contradiction.** `REPORT_REVISED.md:204` says "it cannot be confirmed that the contigs picked by the similarity filter are the same ones the page used". Section 7 also says the contigs came from reading only a prefix of each assembly. The page gives accessions only. It is true only for AP040136.
- **Smallest fix.** Write "the same published genome (AP040136) and contigs selected from the page's ENA analyses (identity with the page's contigs not confirmable)". Apply the same wording in README, feedback and FIX_LOG.

## (iii) NON-BLOCKING suggestions (most useful first)

1. **tRNA quality flags are undisclosed** (`TableS2`, rows for the clade).
   - All 3 clade tRNA(UUG) calls carry `pseudo` (scores 20.1, 30.3, 41.0).
   - The AP040136 tRNA(CUG) is `pseudo,IPD:-2.90` with isotype model Glu (this one is disclosed in section 4).
   - The ERZ28654971 tRNA(CUG) (score 46.8) has isotype model Gly (IPD -20.5) and the ERZ28654971 Glu(UUC) has isotype model Gly (IPD -36.3).
   - 9 of 67 rows have an isotype mismatch and 4 are pseudo.
   - "A1:U72 in 3 of 3 clade UUG genes" (report table, feedback item 5) therefore rests on three pseudo-flagged calls. The claim is only a re-check, so this is not blocking, but add one clause.
2. **"Significant in 3" is uncorrected.** F3 is labelled descriptive in the registry. ERZ21818090 T100 p = 0.014 gives 0.057 after x4 (0.17 after x12). Write "p < 0.05 uncorrected in 3; ERZ21818090 does not survive correction".
3. **Sidedness is not labelled in the README or the feedback text.** The stratified exact p (9.1e-10, 1.3e-6, 8.1e-4) is one-sided, while the pooled Fisher p is two-sided. The report labels this in its tables; the feedback and README do not.
4. **"Every number below is written by a script"** (`REPORT_REVISED.md:8`, `AI_DISCLOSURE.md`) is overstated. Typed in the templates:
   - data-derived: "17 comparisons" (`r8_summary.json` has it), "Four of the six reference domains not detected", "none does at T100";
   - quotations of withdrawn claims: "6/14", "0.037 vs 0.016, 1.23e-23", "3/24", "O/E 3.24x", "4.1-fold", "8/8";
   - method constants: 60 aa, 28%, E <= 1e-5.

   `check_text.py` only checks that recorded values appear in the text, not the reverse. Reword ("every data-derived number except ...") or convert the first group to placeholders.
5. **Clade CAA is itself anomalous and not discussed.**
   - CAA sits at Glu in 11.2% of clade E/Q sites at T100 (15.3% at T80), against 2.0-2.8% (6-9%) in controls.
   - Non-E/Q conserved residues are 22.8% for CAA and 21.2% for CAG, against 6.6% and 7.9% in controls.
   - The report notes the non-E/Q excess ("cause not investigated") but not the CAA-at-Glu excess. Together they say the clade's alignments have a higher noise floor, so control-vs-clade contrasts are partly confounded. The within-clade CAG-vs-CAA contrast is not.
   - Add one sentence.
6. **Fig. 1C silently drops Zinderia** (GCA_000147015.1; 0 E / 2 Q at T80), because `fig1_revised.py` skips genomes with fewer than 3 E+Q sites. The legend says "endosymbiont genome <250 kb" and 5 of 6 are drawn. Add a caption note. Fig. 1A pools the contigs, while the claim is AP040136 alone; adding an AP040136-only bar (13/14 at T100) would match the text.
7. **README row 2** ("signal is not what drift would give") quotes only the pooled four sequences (1 vs 29.1, p = 6.1e-14). Add the AP040136-alone number (1 vs 10.3, p = 1.2e-4). Add the report's caveat that the expectation assumes genome-wide CAG/(CAG+CAA) share is fair for Gln sites. My check with the share computed from sites in the per-site table, instead of the genome-wide share, gives similar results (T100 1 vs 25.9, p = 3.9e-12; T80 3 vs 41.6, p = 5e-17), so the assumption is not fragile.
8. **Wording.**
   - "genomes of matching GC content" (`REPORT_REVISED.md:6`): the set is GC at or below the clade's maximum, 13.5-33.8%, and 7 of the 12 are bacteria.
   - "different code" is ambiguous with the genetic code; say "independently written code".
   - Section 5 calls the Fitch results "this null" although test B has p = 0.0012 in the direction of the claim (0/599 vs 16/1146). Say "low power".
   - "an independent Claude subagent" (`REPORT_REVISED.md:268`) vs "separate" in `AI_DISCLOSURE.md`. It is the same model family as the fixer.
9. **`EV2`/`EV3`/`EV4` labels in the feedback text** (lines 11, 15, 17) do not occur in the snapshot. Use section names, or confirm them against the live page.
10. **AI disclosure.**
    - It names the tools but no model identifiers, versions or dates. Add them.
    - It asserts that "the author ... checked the results and revisions". That is the author's statement to confirm.
    - It does not say that the conjecture page itself is Claude-authored (relevant for "independent").
11. **Hygiene.**
    - Absolute paths remain in `audit/SCREENING_REVIEW_199.md:5` and in `audit/screening/s1-s4*.py` (4 files). These are outside the checked list, but README points readers to the review.
    - `FIX_LOG.md:46` and its template contain the literal string `/Users/...` (benign, but it trips a grep).
    - Tool-generated logs and outputs carry `/Users/kamen/...`: `audit/fix/logs/{infernal,trnascan}_*.log`, `results/r3/*.dom`, `rp_tree.iqtree`, `rp_tree.log`, `results/r5/*domtbl.txt`, `results/trnascan/*.log`/`*.stats`. README line 77 discloses this, so it is not blocking.
    - No `.gitignore` exists. The checklist suggests one; create it now (`audit/downloads/` is 1.4 GB, `audit/tools/` 234 MB).
    - The superseded `REPORT.md` ("COMPUTATIONALLY PROVED (~99%)") and `ANTHROPIC_FEEDBACK.txt` still sit at the root with no banner (they cannot be edited). Archiving is the checklist's step 1, unexecuted; do it, with a manifest entry, when the repo is created.
    - `README.md:6` says the superseded files are "in the project root", which is wrong once they are archived.
    - `CITATION.cff` says `license: MIT` only, while the README gives text under CC BY 4.0 (CFF allows a list).
    - `requirements.txt` is unpinned, while the report lists exact versions.
    - `FIX_LOG.md:47` ("modelled on the conjecture-152 repository") is an internal reference that should not be published.
    - The repository URL is a guess (the checklist says so).
12. **Compute claim.** "Single-threaded or two threads" (`REPORT_REVISED.md:272`): `r1_rerun_persite.py` defaults to `--threads 4` and no log records the value used. Unverifiable.
13. **Hodgkinia code-4 evidence** is weak (18 of 79 UGA sites with a Trp top homolog). The table says "only consistent with".
14. **Section 1 table order.** Pooled results come first, while the claim is AP040136 alone. Reorder the tables (see B1).

## (iv) Independent recomputations

All matched.

| # | Quantity | Source | My result | Report |
|---|---|---|---|---|
| a | Clade, 4 sequences: CAG E/Q vs CAA E/Q; pooled OR; Fisher p | `r1_persite.tsv.gz`; T80 = n_hom>=3 & top_n/n_hom>=0.8; T90 = >=5 & >=0.9; T100 = >=5 & 1.0 | T80 45/3 vs 33/182, OR 82.7, p 9.6e-26; T90 30/2 vs 18/137, OR 114.2, 6.2e-20; T100 25/1 vs 14/111, OR 198.2, 1.5e-17 | same |
| a | AP040136 alone | same | T80 22/2 vs 14/71 (p 1.2e-11); T90 14/1 vs 9/53; T100 13/1 vs 6/45 (p 2.1e-8) | same |
| a | 3 contigs alone | same | T80 23/1 vs 19/111; T90 16/1 vs 9/84; T100 12/0 vs 8/66 (p 8.2e-10) | same |
| a | Per sequence, T100 | same | ERZ28654971 8/0 vs 4/31, 3.4e-6; ERZ21818090 2/0 vs 3/33, 0.014; ERZ925373 2/0 vs 1/2, 0.40 | same |
| b | Anti-drift, clade, T100 | per-genome CAG share from `r1_genome_stats.tsv`: 0.224, 0.214, 0.354, 0.382 | 112 Q-called sites, 1 observed, 29.1 expected, Poisson-binomial p 6.14e-14 | same |
| b | Anti-drift, clade, T80 / T90 | same | T80: 185 sites, 3 vs 47.8, p 2.4e-20; T90: 139 sites, 2 vs 36.0, p 6.5e-16 | same |
| b | AP040136 alone, T100 | same | 46 sites, 1 vs 10.3 | same (p 1.2e-4) |
| c1 | GC-matched controls (12 genomes with GC <= 33.77%) | persite + genome stats | CAG 111 E / 1705 Q (T80), 18 E / 879 Q (T100); CAA 303/4061 and 50/2137 | same |
| c2 | Spearman, GC vs CAG Glu share, n = 20 | same | T100 rho 0.807, p 1.7e-5; T80 rho 0.368, p 0.110 | same |
| c3 | AT-rich endosymbionts (GC < 30%) CAG E/Q | same | T100 0 E / 16 Q; T80 3 / 28 | same |
| c4 | Non-E/Q shares | same | clade CAG T100 7/33, T80 45/93; CAA 37/162, 134/349; controls CAG 168/2137, CAA 194/2946 (T100) | same |
| c5 | tRNA tallies | `TableS2` (register OK) | archaeal Gln 12/12 A:U, 51:63 G:C 3/12; Glu 11/11 G:C; clade CUG 2/2 G:C at both positions; clade UUG 1:72 A:U 3/3 | same |
| c6 | Ortholog-collapsed, stored | `r2_core_tests.tsv` | T100 24/1 vs 14/77, p 4.7e-14; T80 43/3 vs 32/121, p 1.4e-19 | same |
| c7 | 66 ortholog families; 3 with all four sequences | `results/ortholog_alns` | 66; counts {2: 39, 3: 24, 4: 3} | same |
| c8 | Drift-ratio fires | `r7_gc3_drift_table.tsv` | 14 labelled controls: 6 at T90 (2 bacteria), 7 at T80 (3 bacteria) | same |
| c9 | Ribosomal tree terminal branches | `rp_tree.treefile` | clade 1.35-2.00 (the four longest); other 31 taxa median 0.155, max 0.795 | same |
| c10 | Page quotations | snapshot | 29/47 and 1; 163/284 and 6; 14/14 G1:C72; 13/14, 61/61, 15/64; 5,970/6,040; 32 vs 274; 3/24; 0.999; three GatDE domains | all match |
| d | `tests_registry.tsv` | `r9_tests_registry.py` | n_total 262; confirmatory 21 (9+6+6); exploratory 29 (27 GC3/CAG-share tests + 2 GC); Bonferroni 0.0170 | arithmetic matches; completeness fails (B2) |
| e | Build reproducibility | scratch copy | `build_report.py` outputs identical; `check_text.py` OK (307 keys); `r2`, `r6`, `r7`, `r8`, `r9` and `fig1` outputs identical | confirmed |

Fig. 1 matches the text: panel A counts 25/26, 14/125, 5/103, 11/399, 38/1277, 30/1517, 17/589, 21/836; panel B 3.8%, 17.4%, 18.0%, 9.6%; panel C is T80 with contigs as open diamonds (Zinderia omitted, see iii.6).

Section (d) answers:
- The family structure is defensible and conservative. The problems are that residue, non-E/Q, bootstrap and pooled section 3 items are missing (B2), and that "primary = T80" was designated after seeing the tiers (disclosed at `REPORT_REVISED.md:253`).
- The confirmatory family excludes F3, which contains p = 0.40 (ERZ925373). That is fine only if no significance statement is made from F3 (iii.2).
- F5 (anti-drift) reuses the same CAG-at-Q cell as the core test, so it is not independent evidence. Bonferroni stays valid under dependence, but README row 2 should not read as a second line of evidence.

## (v) Status of the review's findings

| Item | Status | Evidence / residual |
|---|---|---|
| F1 verdict wording | Closed | Assessment line 5 is "supported ... mechanism untested". Banned words appear only in quotation or the withdrawal table. Residual: B1 (headline tier), B4. |
| F2 tRNA as replication | Closed (caveat) | Section 4 "This is not new"; n = 2; page counts 14/13/15 of 64; "8/8 = 100%" withdrawn (archaeal Gln G51:C63 is 3/12). Residual: iii.1 (quality flags). |
| F3 exchange test | Closed (option b) | Section 5: 31-35% identity, gene bootstrap CIs, all five Fitch tests, O/E removed, top-5 corrected (GAG's fifth is CAA). Residual: "null" wording (iii.8). |
| F4 controls | Closed | 9 archaea + 5 bacteria named in `control_annotation.tsv`; "6/14" is T90 (2 bacteria), 7 at T80 (3 bacteria); 0.037 vs 0.016 attributed to T80; GC3 tested (R7), claim withdrawn. |
| F5 clade sequences | Closed, with a contradiction | Contig lengths 160.5/116.7/58.5 kb; selection rule and prefix-reading disclosed. Residual: B4. |
| F6 replicates | Closed | "Same direction in all 4, p < 0.05 in 3, ERZ925373 uninformative (p 0.40)". Residual: iii.2. |
| F7 thresholds and p | Closed | Three tiers side by side; T80 now "the page's convention", not "preset"; pooled p 1.5e-17; independence caveat. Residual: B1. |
| F8 anti-drift statement | Closed | 1 vs 29.1 (T100), 3 vs 47.8 (T80); recomputed (b) and robust to local codon share. |
| F9 figure | Closed (nit) | 1A labelled E/(E+Q) with counts; 1B computed from JSON, no typed O/E; 1C "sequence length" with contigs marked. Nit: iii.6. |
| F10 GatDE | Closed | Pfam run (R5); helical 8.7% reported; "all domains present / Closed" withdrawn; Lys252 corrected. |
| F11 feedback text | Closed, with open residuals | `ANTHROPIC_FEEDBACK_REVISED.txt` matches F1-F10, but needs the B1, B2, B4 and iii.2, iii.3, iii.9 edits. |
| R1 code 4 for Nasuia/Zinderia, per-site table | Closed | 22 of 24 genomes identical in 56 columns; the 2 changed are the intended ones; per-site table has genome, ORF, position, codon, residues; Nasuia 42/67 and Zinderia 156/223 Trp. |
| R2 gene-level bootstrap and ortholog-collapsed counts | Closed | Reproduced; stratified exact, collapsed and bootstrap all as reported. ORF-level dependence for AP040136 alone is unquantified (B1). |
| R3 clade membership of contigs | Partly closed | Tree done (35 taxa, 6751 columns; UFBoot 100; four longest branches; ERZ925373 has 8 markers; page's relatives unavailable); only accession-level match to the page. The report honestly labels it "consistent, not demonstrated". |
| R4 tRNA re-call and Table S2 | Closed (caveat) | tRNAscan-SE/Infernal on 24 genomes; AP040136 CUG recovered; GFF recall 30/30; 60 of 67 register-OK. Caveat: iii.1. |
| R5 GatDE Pfam | Closed | Six domains fetched, 2 detected above GA and 4 not detected; archaeal references pass 15/15 (GatD_N 14/15). |
| R6 03b code or drop | Closed | Claim dropped; counts rebuilt and equal to the original JSON; typed O/E gone. |
| R7 GC3 test | Closed | Spearman 0.15 / -0.02 / -0.06 (p 0.51 / 0.95 / 0.81); claim withdrawn. |
