# Conjecture #199: final re-check of the fixer's last changes (Claude, 2026-12-20)

## Verdict: A

Nothing blocking remains. Antigravity's original files are byte-identical: `shasum -c audit/fix/logs/original_manifest_sha256.txt` gives 268 OK, 0 mismatches. Nothing has been pushed or submitted.

## The two last fixes: both verified

1. **Controls wording**
   - **The claim matches the page.** I parsed the saved page snapshot against `r1_genome_stats.tsv`:
     - all 14 of the 14 archaeal/DPANN controls are on the page's control list;
     - 8 of the 12 low-GC controls are on it;
     - none of the six endosymbionts is.
   - **The text says what the check shows.** `REPORT_REVISED.md:6` says what is new (the six endosymbiont genomes, code-corrected, plus a site-level re-analysis of the page's own low-GC controls) and notes that the page reports four A+T-rich controls.
   - **Other places updated.** Feedback item 3 and README row 3 say the same.
   - **Low-GC totals recomputed:** 12 controls, 7 of them bacteria. Totals are CAG 111 E / 1705 Q at T80 and 18 E / 879 Q at T100, as reported.
2. **README status cells.** All three rows now read "Consistent with" (README:14–16). The drift row says it is a second view of the same observation, not independent evidence.

## Independent recomputation
My own code, reading `r1_persite.tsv.gz`: `audit/final_check/v1`–`v3`. The v1 and v2 scripts and their output files are in `audit/final_check/` too.

- **AP040136 alone, exact test stratified by ORF (one-sided):** 1.3262e-6, 2.2541e-4 and 8.1066e-4 at T80, T90 and T100. The counts match: T80 22E/2Q vs 14E/71Q (36 ORFs, 13 informative), T90 14/1 vs 9/53, T100 13/1 vs 6/45.
- **Worst case over every removal of three informative ORFs:** 2.08e-3, 1.68e-2 and 4.37e-2 over 286, 120 and 84 fits. This matches the reported 0.0021, 0.017 and 0.044.
- **The same sentence appears in all four places** (assessment line 6, section 1a, README row 1, feedback item 1). T100 is flagged marginal.
- **Pooled four-sequence test, with strata rebuilt from the saved alignments:** 1.03e-16 at T80 and 9.08e-10 at T100. Reported: 1.0e-16 and 9.1e-10.
- **Test registry:** 912 tests in 20 families, 328 after excluding the 584 ORF-level refits. The 21 confirmatory p-values have a largest of 8.1066e-4, which is 0.0170 after multiplying by 21.
- **Anti-drift expectation:** AP040136 alone has 1 observed against 10.3 expected (p ≈ 1.2e-4, my arithmetic). Pooled T100 has 112 Q-called sites, 29.1 expected, 1 observed. These match my own screening values.
- **Section 10:** all four of the page's Limitations paragraphs, read from the snapshot, are paraphrased correctly. "Five of the six endosymbionts are smaller than AP040136" is correct (Sulcia is 245.5 kb).
- **tRNAscan-SE re-call:** the AP040136 tRNA(CUG), absent from the original table, is now present with G1:C72 and G51:C63, flagged pseudo. The ERZ28654971 CUG gene has the same two pairs. The report says this replicates the page, not a new finding.
- **Genetic code:** Hodgkinia, Zinderia and Nasuia are run with code 4; Carsonella, Sulcia and Tremblaya with 11, per their GFF `transl_table`.
- **Figure:** 1A shows E/Q counts and denominators, 1B says pair counts are not mutation counts, 1C is labelled "sequence length" with contigs marked and bacteria flagged.

## What I did not re-run
I did not re-run DIAMOND, IQ-TREE, tRNAscan-SE or hmmscan. The clade counts in the fixer's rerun equal the original Antigravity counts exactly, which supports the rerun's fidelity. Re-running the heavy tools would add nothing the stored-table checks can't already show.

## Optional nits (none blocks release)
- `audit/fix/scripts/r8_robustness.py:217` still has a comment "D. GC-matched controls". The report text says "low-GC".
- `REPORT_REVISED.md:6` is one very long paragraph.
- **Before any push, the user must confirm** the README's email, ORCID and licence lines, and that the GitHub repository name `kamenlevi/claude-conjecture-199` (in `CITATION.cff`) is a guess. `SUBMISSION_CHECKLIST.md` step 3 already says so. The checklist also says to archive the superseded `REPORT.md`, `ANTHROPIC_FEEDBACK.txt` and `figures/Fig1_*` first (step 1).

## Residual limitations, all disclosed in the text
- Clade membership of the three contigs is consistent with the ribosomal tree but not demonstrated. The main claim rests on AP040136 alone.
- Site-level p-values assume independence, and T100 is marginal under adversarial ORF removal (0.044).
- The primary threshold was named after all three had been seen. T80 is the page's own convention, and AP040136 is the genome of the page's own unblinded test.
- Alignments cannot show translation; mass spectrometry would.
