# Fix log for Conjecture #199 (fixer session, 2026-12-20)

Implements `audit/SCREENING_REVIEW_199.md` (verdict "C as submitted, B after fixes"). Originals (`REPORT.md`, `ANTHROPIC_FEEDBACK.txt` and `figures/Fig1_*`, now in `original_antigravity_superseded/`; `scripts/`, `results/`, `tables/`) are unchanged (SHA-256 manifests in `audit/fix/logs/`: the first records the original locations, the second the locations after archiving, with identical hashes); the revised versions live in `audit/fix/` and supersede them. Every number in the revised text is filled from a result file by `scripts/build_report.py` (`numbers_used.json` lists key -> value).

An independent subagent recomputed the numbers from the source tables (`logs/number_check_report.md`, written about the previous build of these files). Its errors and wording warnings were fixed in this build (R2 was rerun once to add the informative-cluster count; every other R2 output was verified identical, copies in `logs/pre_r2b/`). Items it could only compare against stored files are listed in its section (c): Fitch counts, tRNAscan-SE and Pfam outputs, both IQ-TREE runs, the DIAMOND per-site table.

## Reruns

| Item | Status | What it shows |
|---|---|---|
| R1 code-4 rerun of *Nasuia*, *Zinderia*, per-site table | done | 22 of 24 genomes reproduce the original table in all 56 columns; only GCA_000147015.1, GCF_000442605.1 change. Evidence for UGA = Trp: Nasuia 42 of 67 UGA sites have a Trp top homolog, Zinderia 156 of 223. Pooled endosymbiont CAG T100: 5 E / 97 Q before, 5 E / 98 Q after. Per-site table: `results/r1_persite.tsv.gz`. |
| R2 gene-level tests and ortholog-collapsed counts | done | T100: pooled p 1.5e-17, collapsed 4.7e-14, gene-stratified exact 9.1e-10, bootstrap OR 95% CI 50-604 (44 clusters). T80: 1.0e-16, CI 29-514. Leave-one-genome-out p 1.3e-16 to 8.2e-10. |
| R3 clade membership of the three contigs | done: consistent, not proven | Supermatrix of 35 taxa x 6751 columns (44 ribosomal-protein families); the 4 clade sequences form one clade, UFBoot 100, with no other taxon inside, but they are also the four longest branches in the tree. Markers per sequence: AP040136 28, ERZ28654971 13, ERZ21818090 26, ERZ925373 8. All three accessions are listed among the page's relatives. Caveats: long branches, single-model tree, 8 markers in ERZ925373, no purity check. |
| R4 tRNA re-call and Table S2 | done | tRNAscan-SE 2.0.12 / Infernal 1.1.5 on all 24 genomes; 60 of 67 Gln/Glu tRNA genes pass register checks; AP040136 tRNA(CUG) recovered (72714-72786 (-), score 28.9, note "pseudo,IPD:-2.90"); GFF recall 30 of 30. New table: `tables/TableS2_trna_gln_glu_tRNAscanSE.tsv`. |
| R5 Pfam / HMM domain search for GatD, GatE | done | GatE GatB_N: detected above GA: domain score 105.2 (GA 23.4), i-E 1.1e-33, 99% of the model; GatD Asparaginase: detected above GA: domain score 88.7 (GA 22.5), i-E 1.1e-28, 89% of the model; GAD, GatB_Yqey, GatD_N, Asparaginase_C not detected. Archaeal references pass GA for GatB_N in 15 of 15. |
| R6 archive the 03b exchange code or drop the claim | done: claim dropped, descriptive rebuild added | The pair counts were rebuilt from the saved alignments (`scripts/r6_exchange_descriptive.py`) and match the original JSON; the observed/expected values and the "decisive" interpretation were dropped (no generating code exists). |
| R7 GC3 test | done: claim not supported, removed | Spearman GC3 vs drift statistic: rho 0.15 (p 0.51) at T80, -0.02 (0.95) at T90, -0.06 (0.81) at T100 across 20 control genomes. |

## Text edits

| Item | Status | Evidence |
|---|---|---|
| F1 verdict | applied | New verdict: "Supported ... mechanism untested". "computationally proved (~99%)", "decisive", "Closed", "Refuted", "New Discovery" now occur in the revised report only inside quotation marks, as withdrawn wording (sections 4-6 and 8). |
| F2 tRNA as replication | applied | Section 4: G1:C72 / G51:C63 in 2 and 2 of 2 clade CUG genes (n = 2); page numbers 14 / 13 / 15 of 64 cited. "Confirming Follow-up #1" and "8/8 = 100%" removed (archaeal Gln G51:C63 in 3 of 12). |
| F3 exchange test | recast as descriptive co-alignment | Section 5: divergence 31-35% identity, gene-bootstrap CIs, all 5 Fitch tests (0 CAG changes in 99-599 opportunities; Test B p = 0.0012, 0.006 Bonferroni), O/E and "1-step vs 2-step" removed, top-5 rank claim corrected (CAG: GAA, AAA, AAT, GAT, TTA; GAG: GAA, AAA, AAT, GAT, CAA). |
| F4 controls | applied | 9 archaea + 5 bacteria, named in `tables/control_annotation.tsv`; the "6/14" statement now reports 6 of 14 at T90 (2 bacteria) and 7 at T80; 0.037 vs 0.016 attributed to T80; GC3 and "explains 3/24" deleted (R7). |
| F5 clade sequences | applied | "AP040136 plus single metagenomic contigs of 160.5, 116.7 and 58.5 kb"; selection rule stated in section 7; membership status per R3. |
| F6 replicates | applied | Same direction in all 4, significant in 3; ERZ925373 uninformative (2 CAG sites, p 0.40). |
| F7 thresholds and p | applied | T80/T90/T100 side by side; T80 marked as the page's rule; pooled p 1.5e-17 (original printed 2.6e-14); site independence caveat. |
| F8 anti-drift | applied | T100: 1 observed vs 29.1 expected CAG at Q sites (p 6.1e-14); T80: 3 vs 47.8. |
| F9 figure | applied | `audit/fix/figures/Fig1_revised.png/.pdf` (1A shows E/(E+Q) counts; 1B computed in code; 1C "sequence length" with contigs marked). |
| F10 GatDE | applied | "all major structural domains present / Closed" removed; window identities given (helical 8.7%); Pfam now run (R5). |
| F11 feedback text | applied | `ANTHROPIC_FEEDBACK_REVISED.txt` matches F1-F10. Not sent. |

## Second round (bar raised to verdict A)

| Item | Status | What was done |
|---|---|---|
| A1 claim not dependent on contigs | done | AP040136 alone and the three contigs alone, same tests (`scripts/r8_robustness.py`, `results/r8_subset_core_tests.tsv`): AP040136 T80 22 E / 2 Q vs 14 E / 71 Q, stratified p 1.3e-6; T100 13 E / 1 Q vs 6 E / 45 Q, p 8.1e-4. Assessment and Conclusions now rest on AP040136 alone. |
| A2 "independent replication" | reworded | Now "independent re-analysis" (same published genome; contigs selected from the page's ENA analyses, identity with the page's contigs not confirmable; different reference set; independently written code); not a replication on new data. |
| A3 "none was tuned on these data" | removed | Could not be verified (T90 and T100 were set by the original analysis); report now states who set each tier. |
| A4 what residue CAG sits at | added | Residue breakdown and per-residue comparison with CAA (`results/r8_residue_breakdown.tsv`, `r8_residue_tests.tsv`): Asp nominally more frequent at CAG sites at T80, not after correction; no other residue. |
| A5 anti-drift independence assumption | added | Per genome (all 24) and collapsed to alignment columns; control spread 0.35-1.59 at T100 (`results/r8_antidrift_per_genome.tsv`). |
| A6 weak AT-rich endosymbiont control | added | low-GC control from all 20 control genomes (12 at or below the clade's maximum GC): CAG at Glu in 111 E / 1705 Q (T80), 18 E / 879 Q (T100); power of the endosymbiont control stated. |
| A7 number of tests | added | Registry of 912 tests in 20 families with Bonferroni over the 21 confirmatory p-values (`results/tests_registry.tsv`, `scripts/r9_tests_registry.py`). |
| A8 absolute paths | fixed | All `audit/fix/scripts/` now locate the project from `__file__`; no absolute home-directory path remains in my scripts, report, log or feedback text. R2 rerun gives byte-identical outputs. Original scripts (not modified) still contain absolute paths. |
| A9 scaffolding | added | `README.md`, `LICENSE`, `CITATION.cff`, `requirements.txt`, `AI_DISCLOSURE.md`, `SUBMISSION_CHECKLIST.md` at the project root (new files; no original file touched), structured like the author's other conjecture repositories. Author details, licence choice and repository URL are the author's to confirm. |
| A10 data provenance | added | SHA-256 manifest of `data/` and the ortholog alignments (`logs/input_data_manifest_sha256.txt`); tool versions listed in the report. |

## Third round (second verifier pass, `logs/verifier_pass2.md`: B, four blocking items)

| Item | Status | What was done |
|---|---|---|
| B1 headline p-value was the best tier | fixed | Assessment, section 1a, README and feedback now quote one sentence: AP040136 alone, one-sided p = 1.3e-6 (T80), 2.3e-4 (T90), 8.1e-4 (T100); the worst case after removing any three informative ORFs is 0.0021, 0.017 and 0.044, T80 holding in every variant and T100 marginal (`r8_robustness.py`, `results/r8_ap040136_orf_sensitivity.tsv`; leave-one-ORF-out, exhaustive worst case over every removal of three informative ORFs, neighbour collapse). The AP040136-alone analysis now comes first in section 1 (1a), before the pooled results (1b); Fig. 1A has an AP040136-alone group. |
| B2 test count was incomplete | fixed | Registry extended (residue-level tests, bootstrap intervals, sensitivity fits, pooled drift-ratio tests): 912 items in 20 families; counting rules stated in section 9. |
| B3 README misquoted the page title | fixed | Quotation replaced with the snapshot title. |
| B4 "same sequences" | fixed | Worded as same published genome plus contigs selected from the page's ENA analyses, identity with the page's contigs not confirmable (report, README, feedback, this log). |
| tRNA quality flags | added | Section 4 states the pseudo and isotype-mismatch flags of the clade tRNA calls. |
| "significant in 3" | reworded | Unadjusted; ERZ21818090 does not survive Bonferroni over four sequences. |
| Clade CAA also at Glu more often than controls' CAA | added | Section 2: the clade's alignments have a higher noise floor; the clade-versus-control contrast is partly confounded, the within-clade CAG-versus-CAA contrast is not. |
| Wording | fixed | "different code" now "independently written code"; Fitch "null" now "low-power tests"; low-GC control described with its real range and bacteria count; the subagent checks described as same model family; "every number" limited to data-derived numbers; compute statement made verifiable; labels EV2/EV3/EV4 removed from the feedback text (not in the page snapshot). |
| Figure | fixed | Fig. 1A: AP040136-alone group added, labels no longer overlap; Fig. 1C caption names the omitted genome. |
| Hygiene | fixed or stated | `.gitignore`, `requirements-lock.txt`, licence list in `CITATION.cff` added; AI disclosure names the model of the revision session; paths in `audit/SCREENING_REVIEW_199.md` and `audit/screening/` (files of the screening session, not edited) and in tool logs are stated in `README.md`. |

## Fourth round (third verifier pass, `logs/verifier_pass3.md`: B, three blocking items; and two additions from the audit coordinator)

| Item | Status | What was done |
|---|---|---|
| B-1 ORF-level range ill-defined, inconsistent across documents | fixed | The "three richest ORFs" variant (tie-dependent) was replaced by the exhaustive worst case over every removal of three informative ORFs (490 fits): 0.0021, 0.017, 0.044. One sentence (1.3e-6 (T80), 2.3e-4 (T90), 8.1e-4 (T100); the worst case after removing any three informative ORFs is 0.0021, 0.017 and 0.044) is used in the assessment, section 1a, README and feedback; "two to three orders of magnitude" restricted to T80; T100 stated as marginal. |
| B-2 test count still incomplete; F1 label contradicted the primary-test definition | fixed | Registry now has 912 items in 20 families (added control-group anti-drift p-values F5c, AP040136 Glu-share intervals in F10, the page-criterion Fisher test F16, and every worst-case fit); F1/F2 roles relabelled. |
| B-3 anti-drift is the same CAG-at-Gln observation as the core test | fixed | Stated in report section 1, feedback item 2 and README; "(new)" removed; registry label says "not independent evidence". |
| Non-blocking items | fixed | Feedback leads with AP040136 alone and gives the low-GC numbers; "GC-matched" renamed "low-GC"; tRNA flags compared clade against controls; Fig. 1A caption says T100; CAA control range includes the GC-rich endosymbionts; "differs little" replaced by the test result; page-criterion (ten reference genomes, 80%) row for AP040136 added; NCBI relatives wording corrected (three plus a possible sister listed by the page; two attempted); page title line corrected; thread-count wording unified; `.gitignore` covers `audit/tools/`; checklist wording; AI disclosure names pass 3. |
| Pass 4 (`logs/verifier_pass4.md`): B, two blocking items | fixed | B-1 "adds controls the page does not have" corrected: 14 of 14 archaeal/DPANN controls and 8 of the 12 low-GC controls are the page's own; the new material is the 6 endosymbionts and a GC-restricted site-level re-analysis (assessment, section 2, feedback item 3). B-2 README status cells for the drift and genome-size rows changed from "Supported" to "Consistent with". Non-blocking: scope of "relatives", page-criterion row labelled an approximation (page: 29 of 47), "five of six endosymbionts are smaller", F11 +1 and F2c wording, registry sorted, pass 4 named in AI-use statements, "GC-matched" removed from README, worst-case 0.0021 shown to two significant figures, section 10 row labels, deamidation control and feasibility sentence. |
| Audit coordinator: cite the page's own Limitations | done | Report section 10 table: each of the page's four Limitations paragraphs against what this analysis adds; tRNA origin (section 4), contig description (section 7) and GatDE (section 6) now cite the page; "unblinded" status of the page's AP040136 test stated. |
| Audit coordinator: "What this cannot settle" | done | Report section 10 paragraph (alignment cannot show translation; mass spectrometry of the proteins would), mirrored in the README table and the feedback text; assessment wording changed to "consistent with". |

## Fifth round (list correction and preprint DOI)

| Item | Status | What was done |
|---|---|---|
| Report section 12 lists what produced what | list correction | Added `r10_page_facts` (writes `page_facts_199.json` from the locally retained page copy), `build_manuscript.sh` (PDF from this report, layout only) and the second hash manifest (`original_manifest_sha256_archived.txt`, after the three superseded files were moved to `original_antigravity_superseded/`). No claim, number or analysis changed. |
| Preprint DOI | inserted | 10.5281/zenodo.25463413 added to the report header, README (Preprint line, Paper line, citation sentence) and the feedback text. `CITATION.cff` and `.zenodo.json` carry only the code DOI, as in the author's other repositories. `manuscript/manuscript.pdf` was rebuilt from the changed report, so it differs from the file first uploaded to the preprint record by these two additions. |

## Things this log does not claim

* The mechanism (tRNA/GatDE) and translation of CAG as Glu remain untested.
* Clade membership: membership of the three contigs is consistent with an independent ribosomal-protein tree (UFBoot 100) and with the page's own list, but not demonstrated (long-branch artefact not excluded, single model, no purity check).
* AU tRNA-origin test was not rerun with the recovered AP040136 tRNA(CUG); a site-heterogeneous (C60 + PMSF) tree check was not run.
* The anti-drift p-values still treat sites (or alignment columns) as independent Bernoulli trials with the genome-wide CAG share as probability; the per-genome control spread is the empirical check.
* Site-level dependence is reduced by gene-level tests but not eliminated.
