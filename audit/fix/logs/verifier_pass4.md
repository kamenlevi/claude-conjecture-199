# Verifier pass 4: Conjecture #199 (independent, adversarial)

Scope: pass-3 items (`logs/verifier_pass3.md`), the fixer's additions (section 10, "consistent with", page citations), then an attack on `audit/fix/REPORT_REVISED.md`, `ANTHROPIC_FEEDBACK_REVISED.txt`, `FIX_LOG.md`, `README.md`, `AI_DISCLOSURE.md`, `SUBMISSION_CHECKLIST.md`, `Fig1_revised.png`, against the page snapshot (`audit/fix/results/conjecture_page_199_snapshot_2026-12-20.html`, text-extracted).
Method: own code (exact-integer DP for the stratified test, own Fisher, own tier rules in integers) on `audit/fix/results/r1_persite.tsv.gz`, `r1_genome_stats.tsv`, `tables/TableS2_*`; the build was redone in a scratch copy (project minus `audit/downloads` and `audit/tools`, `nice -n 15`, one thread, no downloads). Only this file was written in the project.

## (i) Verdict: B

Every pass-3 blocking item is closed and every number I recomputed matches; the build is byte-identical. It is not A because I found two things a publication reviewer would stop on, both one-sentence or one-cell fixes:

1. A statement about the page that is false for 8 of the 12 genomes it names (the "controls the page does not have" claim).
2. The README status column still says "Supported" for the drift and genome-size rows, after the assessment was deliberately lowered to "consistent with".

## (ii) BLOCKING

### B-1. "Adds controls the page does not have" is wrong for the low-GC control set, and the page's own controls are never acknowledged
- Quote: `REPORT_REVISED.md:6`: "The work adds controls the page does not have (six complete endosymbiont genomes under 250 kb with the genetic code corrected, and 12 control genomes whose GC is at or below the clade's maximum, 7 of them bacteria)".
- Evidence (my check, snapshot "Control genomes" list, page lines 76-103, against `r1_genome_stats.tsv` and `r8_gc_matched_controls.tsv`):
  - All 14 genomes labelled "archaeal/DPANN" are on the page's own control list (14 of 14 accessions found).
  - Of the 12 low-GC controls, 8 are the page's controls; only the 4 AT-rich endosymbionts are not on the page's list, and those are already counted in the "six".
  - The page itself reports A+T-rich controls ("CAG scored near 0 across four A+T-rich controls", pooled score -0.06; 16 of 16 controls with >=10 CAG sites favour Gln) and names reduction/AT-richness as the bias it tests. No document says that the controls in section 2 are mostly the page's own (`REPORT:130` and `:291` only list accessions; `README:16` and `FEEDBACK:11` do not say it).
- What is new is the six endosymbiont genomes (bacteria) and a GC-restricted, site-level re-analysis of the page's controls. That is a smaller claim than "adds controls".
- Smallest fix: at `REPORT:6` write "adds six endosymbiont genomes the page does not use (genetic code corrected) and a GC-restricted re-analysis of the page's own control genomes (8 of the 12 low-GC genomes are on the page's control list; the page also has four A+T-rich controls)". Put one sentence in section 2 (near `:128`) and in feedback item 3 (`:11`) and README row 3 (`:16`).

### B-2. README status cells say "Supported" for rows the report only calls expectation or exploratory
- Quotes: `README.md:15` (row "The signal is not what drift would give", status "**Supported**; a second view of the same observation ..."); `README.md:16` (row "Not explained by small or low-GC genomes", status "**Supported** (exploratory control ...)").
- Against: `REPORT:81` "It is an expectation, not a proof"; `REPORT:272` (the page's genome-size limitation "stands for archaeal genomes"); page limitation 1 (drift excluded in only five to nine of ten relatives). Row 1 of the same table (`README:14`) says "Consistent with". The README table is the first thing a reader sees.
- Smallest fix: set both status cells to "**Consistent with**" (keep the caveats after it) and reword the row-2 claim cell to "The depletion at Gln sites is what a reassignment predicts, not what a codon-usage expectation gives".

## (iii) NON-BLOCKING (most useful first)

1. **Scope of "relatives" is not stated.** `REPORT:5` and `FEEDBACK:5` say "consistent with CAG being read mainly as glutamate in this lineage". The conjecture is "Sukunaarchaeum and most known relatives"; the page's ten-relative result (163/284) was not re-tested, and none of the page's NCBI/JGI/Logan relatives was analysed (three contigs, membership unconfirmed). Add: "the page's ten-relative result is not re-tested; the evidence here is AP040136 plus three contigs of unconfirmed membership".
2. **Page-criterion row (`REPORT:12`).** My recomputation is correct (CAG 9 E / 0 Q vs CAA 12 E / 40 Q, p = 1.69e-5), but it does not reproduce the page's own 29 E / 1 Q for the same genome (different reference set, per-organism counting). Say "an approximation of the page's criterion; the page reports 29 of 47 sites". The page also says the test "had preset criteria and followed an inspection of 14 sites" (Method, Sukunaarchaeum paragraph); `REPORT:273` gives only the "unblinded" label. The page names the genome GCA_059737155.1 in Inputs and AP040136 in Data; one clause saying they are taken as the same would help. The sentence at `:12` ("a different criterion again") repeats the one before it.
3. **"The endosymbionts are smaller than the clade's genomes"** (`REPORT:272`, `FEEDBACK:11`). Five of six are smaller than AP040136 (238.0 kb); Sulcia is 245.5 kb (`r1_genome_stats.tsv`). Say "five of the six are smaller than AP040136".
4. **Registry literalness.**
   - `REPORT:172` reports a recomputed pair-level Fisher p (2.0e-20, `naive_pair_level_fisher_p_not_valid` in `r6_exchange_descriptive.json`) that is not in the 911; add 1 to F11 or say it is excluded.
   - F2c "smallest p 9.0e-6" (`REPORT:253`) is the smallest of the 9 summary values, not of the 584 fits (true minimum 1.5e-7, T80 triples).
   - 584 of 911 are refits; say "327 excluding the ORF-level refits".
   - The table lists F16 before F13.
5. **AI-use statements disagree.** `AI_DISCLOSURE.md:8` names passes 2 and 3; `REPORT:292` (and the template) names pass 2 only. Add pass 4 (this file) to `AI_DISCLOSURE.md:8`, `REPORT:292` and `FIX_LOG.md`. `AI_DISCLOSURE.md:12` has "numbers ... is written" (grammar) and still implies all results statements are script-written; `REPORT:200` ("Four of the six reference domains") is typed.
6. **Leftover "GC-matched".** `README.md:81` ("anti-drift expectation and GC-matched controls"), while `FIX_LOG.md:72` says it was renamed. Also the `r8_robustness.py` docstring ("D. GC-matched controls"); the file name `r8_gc_matched_controls.tsv` is fine but the report could add "(low-GC controls)" where it cites it.
7. **Rounding.** `REPORT:6/29/263` give the T80 worst case as 0.002 (value 0.00208; the others have two significant figures) and "up to three orders of magnitude" (it is 3.2). Write 0.0021 and "about three orders".
8. **Section 10 table, row 3** pairs a Limitations sentence with the "unblinded" label, which is main text and a figure caption on the page, not one of the four Limitations paragraphs. Label it "(page, main text)".
9. **"What this cannot settle"** is accurate and names the experiment (mass spectrometry of the proteins, Glu at CAG-encoded and Gln at CAA-encoded positions of the same proteins). Optional: name Gln-to-Glu deamidation as the artefact the CAA-position control addresses, and note that the organism is uncultured, so "requires" is a statement about evidence, not feasibility.
10. Feedback text is about 7.5 kB with eight items; consider a one-page version for a feedback form (not a correctness issue).

## (iv) Independent recomputations (all from `r1_persite.tsv.gz`, own code)

| Quantity | My result | Report / file | Status |
|---|---|---|---|
| AP040136 counts CAG E/Q vs CAA E/Q; ORFs; informative ORFs | T80 22/2 vs 14/71, 36, 13; T90 14/1 vs 9/53, 29, 10; T100 13/1 vs 6/45, 26, 9 | same | match |
| Stratified exact, one-sided | 1.3262e-6; 2.2541e-4; 8.1066e-4 | same | match |
| Leave-one-ORF-out worst | 1.2538e-4 (`22_172133_174221_p`); 1.2377e-3, 3.3730e-3 (`63_131791_132832_m`) | 1.3e-4; 0.001; 0.003 | match |
| **Worst case, every triple of informative ORFs** | **2.0820e-3 (286 fits); 1.6818e-2 (120); 4.3651e-2 (84)**; 490 fits in all | 0.002, 0.017, 0.044; 490 fits (`r8_ap040136_orf_sensitivity.tsv`, `REPORT:29`) | **match** |
| Worst triples (T80) | `11_156128_159419_m`, `22_172133_174221_p`, `31_177807_179388_m`; T90/T100: `11_156128_159419_m`, `23_192777_194742_p`, `63_131791_132832_m` | not listed | no tie issue |
| Neighbour-collapsed | 9.0e-6; 4.5e-4; 1.24e-3 | same | match |
| **Page criterion** (n_hom >= 10, >= 80%; E/Q sites) | CAG 9 E / 0 Q vs CAA 12 E / 40 Q; two-sided Fisher 1.695e-5 (a strict ">80%" would change CAA E to 10) | `r8_summary.json`, `REPORT:12`, F16 | match |
| Registry | 9+6+6+12+12+6+72+60+29+5+2+32+6+9+584+9+1+39+9+3 = **911**, 20 families; F2c = 91 leave-one-out + 490 triples + 3 collapses = 584; F10 = 28 + 4; F5c = 9; F13 = 37 residue rows + 2; F7 = 27 + 2; F6 = 20 x 3 | same | match, literally from the result files, except the one item in iii.4 |
| Bonferroni | F1 9.0808e-10 x 9 = 8.17e-9; F2 8.1066e-4 x 6 = 4.86e-3; F5 7.0155e-14 x 6 = 4.21e-13; 21 confirmatory: 8.1066e-4 x 21 = 0.01702; 0.044 x 21 = 0.92 | same | match |
| tRNA flags (`TableS2`) | clade 8 rows: 4 pseudo, 4 isotype mismatch; controls 59 rows: 0 pseudo, 5 mismatch | `REPORT:160` | match |
| Ribosomal tree | clade terminal branches 1.35-2.00; other 31 taxa median 0.15, max 0.79 | `REPORT:214` | match |
| Swiss-Prot | 19,926 + 12,476 = 32,402 entries; six taxon IDs for the model bacteria | `REPORT:12` | match |
| NCBI relative zips | `unzip -l` finds no central directory in either zip | "truncated" (`REPORT:214`) | match |

## (v) Page statements checked against the snapshot

Accurate and not overstated: four Limitations paragraphs (page lines 17, 25, 32, 39) paraphrased correctly in `REPORT:271-275`; "unblinded" label (page: "(unblinded test)"); 12 metagenome contigs including at least two closed circles; 0.999 support; 35,368 proteins and ten model bacterial strains against our 32,402 and six; three NCBI relatives plus GCA_041443045.1 as the possible sister genome; 29/47 and 163/284; 5,970/6,040, G51:C63 13 of 14, 61 and 15 of 64; Follow-up 1; "three GatDE domains" undetected; "five to nine of ten relatives" and "3 of 24"; the T80 convention (three homologs, 80%) and the DIAMOND "ten reference genomes and 80%". `REPORT:3` quotes the conjecture exactly ("most known relatives"). No tRNA-origin, contig-description or GatDE weakness is presented as an audit discovery (all three cite the page). The one remaining case is the control set (B-1).

Translation and mechanism: no text claims more than "consistent with" or "untested" (`REPORT:5-6`, `:279`, `FEEDBACK:5` and `:23`, `README:21`); `README:15-16` is the exception for drift and genome size (B-2).

## (vi) Rebuild identity

Scratch copy, `nice -n 15`, one thread: `r8_robustness.py`, `r9_tests_registry.py`, `build_report.py`, `check_text.py` (OK, 348 keys), then also `r2`, `r6`, `r7`, `fig1_revised.py` and a second `r9` + `build_report` + `check_text`. `cmp` against the live files: `REPORT_REVISED.md`, `ANTHROPIC_FEEDBACK_REVISED.txt`, `FIX_LOG.md`, `README.md`, `numbers_used.json`, `numbers_all.json`, `tests_registry.tsv` and `.json`, all seven `r8_*.tsv` and `r8_summary.json`, `r2_*`, `r6_*`, `r7_*`, TableS1/S3 and `Fig1_revised.png`: all identical (file mtimes confirmed fresh). Live project, read-only: `shasum -a 256 -c audit/fix/logs/original_manifest_sha256.txt` = 268 OK, 0 mismatches, no extra files in `scripts/`, `results/`, `tables/`, `figures/`; `input_data_manifest_sha256.txt` = 204 OK, 0 failures. No absolute home-directory path in the README, report, feedback text, FIX_LOG, AI disclosure, checklist, CITATION, templates or `audit/fix/scripts/` (grep). Remaining ones are in `logs/verifier_pass2.md`, tool logs and `results/r5` tool output, as `README:77` says.

## (vii) Closure table

| Item | Status | Evidence |
|---|---|---|
| **B-1** ORF-level range | **Closed** | One sentence in `REPORT:6`, `:29`, `:263`, `README:14`, `FEEDBACK:7`, `FIX_LOG:69`; exhaustive triples at `r8_robustness.py:70-72`; "most adversarial"/"richest" and 0.020 gone (grep); "orders" limited to T80; T100 marginal. Recomputed (iv). Nit iii.7 |
| **B-2** test count and F1 label | **Closed** | 911 in 20 families; F5c, F10 + 4, F16, every fit counted; F1 role string fixed (`REPORT:239`, `r9_tests_registry.py:36`). Nit iii.4 (one discarded p-value uncounted) |
| **B-3** anti-drift independence | **Closed** | `REPORT:81`, `:244`, `FEEDBACK:9`, `README:15`; "(new)" gone. Residual: README status word (new B-2) |
| iii.1 feedback leads with pooled; "GC-matched" | Closed, nit | `FEEDBACK:5` and `:7` lead with AP040136; item 3 now has 111 E / 1705 Q and 18 E / 879 Q; "low-GC". Leftover `README:81` (iii.6) |
| iii.2 tRNA flag framing | Closed | `REPORT:160`, verified 4/8 vs 0/59, 4/8 vs 5/59, ERZ28654971 Glu(UUC) named |
| iii.3 Fig. 1A tier | Closed | `REPORT:60`; panel title "(T100)" in the figure |
| iii.4 clade CAA range | Closed | `REPORT:126` "2.0% to 4.0%" |
| iii.5 "differs little" | Closed | `REPORT:56` "p = 0.10 ... 10 percentage points" |
| iii.6 thread wording | Closed | `README:77`, `REPORT:296` |
| iii.7 AI disclosure | **Partly closed** | `AI_DISCLOSURE.md:8` has pass 3 and "version not recorded"; `REPORT:292` still pass 2 only; grammar and typed counts (iii.5) |
| iii.8 release hygiene | Closed, nits | `.gitignore:3` ignores `audit/tools/`; `SUBMISSION_CHECKLIST` no longer names conjecture-152; README gives tool sites (`:62`), the path caveat (`:77`) and the lock-file role; the manifest-regeneration note is only in checklist step 4 |
| iii.9 statements about the page | Closed | `REPORT:3`, `:12`, `:214`, `:273`; page-criterion tier added (F16). Nit iii.2 |
| iii.10 "supported" wording | Closed | `REPORT:5` "consistent with". Residual README (new B-2) |
| Coordinator (a): section 10 | Done, accurate | table maps the four Limitations paragraphs; row 3 nit (iii.8) |
| Coordinator (b): "consistent with" | Done in report, feedback, README row 1 | not in README rows 2-3 (B-2) |
| Coordinator (c): page citations | Done | tRNA origin (`REPORT:163`), contigs (`:208`), unblinded (`:12`, `:273`), GatDE (`:200`); control genomes not done (B-1) |
| "What this cannot settle" | Accurate, names the experiment | `REPORT:279`, mirrored at `FEEDBACK:23` and `README:21`. Optional iii.9 |

With B-1 and B-2 fixed (a few lines in the templates and one rebuild of `build_report.py`, then `check_text.py`), I would give A; iii.1-iii.5 are worth doing in the same edit.
