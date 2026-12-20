# Conjecture #199: Phase 1 screening review (Claude, 2026-12-20)

**Conjecture.** *Sukunaarchaeum* and relatives read the glutamine codon CAG as glutamate.

- **Project:** /Users/kamen/.gemini/antigravity/scratch/conjecture-199 (not a git repo). No Antigravity file was modified.
- **Scratch checks:** `conjecture-199/audit/screening/` holds scripts s1–s4 and their `.out` files. Each runs in seconds.

## Verdict: C as submitted, B after the fixes below

**The core result is sound and robust.** At conserved sites, CAG sits at glutamate positions and almost never at glutamine positions, while CAA behaves as glutamine. This holds:
- at all three thresholds (T80, T90, T100);
- in AP040136 alone;
- with any one clade sequence left out;
- against six small endosymbiont genomes.

This is an independent replication of what the conjecture page already shows; the page used the same masked-DIAMOND approach and found 29 of 47 E vs 1 Q for *Sukunaarchaeum*.

**But several headline claims do not hold as written:**
- **The "decisive 66-ortholog exchange test" doesn't refute drift.** It compares sequences about 30% identical, where "1-step vs 2-step" mutational logic does not apply. Its O/E values are typed into the figure script by hand. Its generating code exists nowhere on disk. The script that does exist (a Fitch test on the tree) found zero CAG events, and that null result isn't reported.
- **The G51:C63 "new discovery" is already on the conjecture page** (13 of 14 CAG tRNAs).
- **The GC3 explanation is asserted, never tested.**
- **5 of the "14 archaeal/DPANN controls" are bacteria.**
- **"Closed" for GatDE isn't shown.**

Most fixes are text edits. Three short reruns would make it a solid B.

## What reproduces exactly
- **Table S1 equals `results/02`.** Clade T100 pooled: CAG 25 E / 1 Q of 33; CAA 14 E / 111 Q of 162. OR = 198.2.
- **The pooled p-value doesn't match.** The two-sided Fisher p on these counts is **1.5e-17**, not the reported 2.6e-14.
- **Threshold sensitivity (s1).** T80 is Anthropic's preset criterion, so T100 is not cherry-picked, and the signal holds at every threshold:

  | Threshold | CAG (E/Q) | CAA (E/Q) | OR | p |
  |---|---|---|---|---|
  | T80 | 45/3 | 33/182 | 83 | 1e-25 |
  | T90 | 30/2 | 18/137 | 114 | 6e-20 |
  | T100 | 25/1 | 14/111 | 198 | 1.5e-17 |

- **Leave-one-genome-out at T100:** p stays between 8e-10 and 1e-16. AP040136 alone gives 13/1 vs 6/45, p = 2e-8.
- **The best anti-drift fact is missing from the report.** If CAG still meant Gln, CAG's genome-wide share of CAA+CAG codons predicts about **29 CAG codons at Gln-invariant sites (T100); 1 is observed.** At T80, about 48 are expected and 3 observed. CAG is purged from glutamine positions; drift cannot do that.
- **Endosymbiont controls (pooled T100): CAG 5 E / 97 Q.** Endosymbionts are reduced bacteria with the standard CAG = Gln. The 14 non-clade controls give 55 E / 1,811 Q. Both match the report.
- **The 03b exchange counts are real.** Script s3 rebuilds every count from the saved `og_*.aln.faa`: CAG↔GAA 114, CAG↔CAA 28, GAG↔GAA 166, CAA↔GAA 132, CAG↔GAG 20, CAA↔GAG 35. It reuses the pair loop that `scripts/03` computes but never saves.
- **A gene-level bootstrap over the 66 ortholog families (s4, 10,000 replicates) keeps the direction:**
  - CAG↔CAA vs GAG↔GAA: OR 0.19 (95% CI 0.11–0.28);
  - CAG→Glu vs CAA→Glu: OR 2.05 (95% CI 1.54–2.75).
  - The signal is spread over 39 families, not driven by one or two genes. The descriptive pattern survives; the interpretation does not (see M1).
- **GatD catalytic motifs are conserved:** Thr101 / Thr177 / Asp178 (METTH numbering) sit in conserved TGGT… and HGTDT motifs.
- **AP040136 tRNA(CUG) (SKNCREG01_t0070, complement 72712..72787) does carry G1:C72 and G51:C63.** I checked this by folding it by hand. The pairs are A1:U72 and A51:U63 in tRNA(UUG). Antigravity's pipeline, however, never put this tRNA into Table S2 (see M5).

## Findings, most severe first

### Critical
1. **The "decisive" exchange test is unreproducible and misinterpreted** (REPORT verdict line, EV1 row, feedback item 2, Fig. 1B).
   - **The code is missing.** No script writes `results/03b_pairwise_exchange_summary.json`; I searched `~/.gemini/antigravity/scratch` and `brain`.
   - **The O/E ratios are hand-typed.** `oe_vals = [3.64, 3.24, 2.51, 1.65, 1.36]` is hard-coded at `scripts/05_finalize_199.py:122`, and no expected-value model exists anywhere. The cited "O/E = 3.24× vs 1.65×" therefore cannot be checked.
   - **The method that does exist found nothing.** `scripts/03` runs Fitch parsimony on the clade tree and records 0 CAG↔GAG and 0 CAG↔CAA changes (99 CAG opportunities). Tests A, C, D and E have p = 1. The report omits this null result and substitutes the pairwise counts.
   - **The sequences are far too divergent for mutational-step logic:**
     - mean masked protein identity to AP040136 is 30–34%;
     - IQ-TREE terminal branches are 0.88–1.58 substitutions per site;
     - only 3 of 66 families are in all four sequences;
     - the bootstrap support on the only internal branch is 66.

     At that distance, aligned codons are separated by many substitutions. Pair frequencies reflect amino-acid meaning times codon usage (GAA is the main Glu codon in these AT-rich genomes), not "1-step vs 2-step" mutation. "Mutational drift cannot make a 2-step transversion+transition 4.1× more frequent" is invalid. The conjecture page counted exchanges only between sequences at least 80–85% identical, for exactly this reason.
   - **The p-values are pseudo-replicated.** Each column with 4 sequences contributes up to 6 pairs, and columns within a gene are not independent. The gene-level bootstrap above is the honest version.
   - **The rank-order claim is wrong.** "Top-5 partners match GAG in exact rank order" is false: GAG's 5th partner is CAA (35), and TTA (33) is 6th. The ranking mostly reflects codon frequency anyway.
   - **What it does show:** within the clade, CAG codons sit opposite Glu codons. That is a second, clade-internal view of the same codon-meaning signal, not an independent refutation of drift.

### Major
2. **"Confirmed (New Discovery)" / "confirming Follow-up #1" is not new.** The conjecture page already reports:
   - G1:C72 in all 14 clade CAG tRNAs;
   - G51:C63 in 13 of 14, a pair found in 61 of 61 reference Glu tRNAs and 15 of 64 Gln tRNAs;
   - A1 retained in tRNA(UUG).

   Antigravity found 2 CAG tRNAs. Follow-up 1 asks whether the Glu-like tRNA binds the archaeal elongation factor better, a biochemical question that sequence data cannot confirm. The claim that tRNA-Gln carries C51:G63 "8/8 = 100%" does not generalize: the page finds G51:C63 in 15 of 64 reference Gln tRNAs.
3. **The control set is mislabelled.**
   - **Bacteria among the "archaeal/DPANN" controls:** GCA_002399785.1, GCA_002404835.1, GCA_002438785.1 and GCA_002483745.1 are *Bacillales* UBA MAGs (labelled "DPANN" in `01_download_data.py:118-121`). GCF_003550015.1 is the bacterium *Anaeroplasma bactoclasticum*. So the set is 9 archaea plus 5 bacteria.
   - **The drift-test hits:** 2 of the "6/14 standard-code archaea" are *Bacillales*.
   - **Thresholds are mixed in one sentence.** 6/14 is the T90 count; the "pooled 0.037 vs 0.016, p = 1.23e-23" is T80, where 7 of 14 fire.
   - **GC3 is never computed.** No script calculates GC3, so "due to GC3 asymmetry" is an assertion.
   - **It cannot "explain Anthropic's 3/24".** Antigravity's version of the drift test fires in 6–7 of 14 controls, more often than Anthropic's 3 of 24.
   - **The fold-ratio can't separate clade from controls.** GCA_018829335.1 has a 10× ratio at T100, the same as AP040136's 9×. Only the absolute CAG E/Q split distinguishes them.
4. **The clade sequences are single contigs, and clade membership is not shown.**
   - "4 purified clade genomes" are AP040136 plus one metagenomic contig each: 160 kb (TARA scaffold_5), 117 kb (NODE_4) and 59 kb (k127_89846).
   - No purity check exists. A contig was selected if it was the top-ranked one and hit at least 6 distinct AP040136 proteins at density ≥0.5 per 10 kb (`01e:127`). Almost any archaeal contig passes that.
   - Indirect support exists: two contigs carry the CAG→E signal, and ERZ28654971 carries a G1:C72 tRNA(CUG), rare in archaea (6 of 6,040 on the page). Using the reassignment signal to confirm membership would be circular, though.
   - Fig. 1C plots contig length as "genome size".
5. **The tRNA table (S2) is incomplete and partly mis-parsed.**
   - **AP040136 tRNA(CUG) is absent** from Table S2 and `results/04`. It is checked only ad hoc in the stdout of `05_finalize`, with a hard-coded slice. Yet the feedback text cites "both recovered clade tRNA(CUG) genes".
   - **A custom cloverleaf parser was used**, not tRNAscan-SE, ARAGORN or Infernal (none are installed here). It mis-registers 1:72: 4 of 16 control rows have non-Watson-Crick 1:72 pairs (A:C, U:C, G:U, C:U).
   - **The same gene appears twice with different calls:** GCF_000017185 at 1029317/1029318 and GCF_000091665 at 764020.
   - **The real control counts are smaller:** 7 distinct Glu and 7 distinct Gln tRNA genes from 6 genomes, including only 2 control CUG genes, and none at all from 7 of the 14 control genomes.
   - **The parser found nothing in two clade contigs** (ERZ21818090, ERZ925373).
   - **The numbering itself is fine.** Sprinzl positions (T54-anchored) are correct whenever the parse register is right.
6. **The GatDE claim "closed (diverged, not absent)" is not shown.**
   - Pfam/hmmscan was never run, so "too diverged for default Pfam gathering thresholds" is untested.
   - **Background-level identity is reported as coverage.** The "domain coverage" figures come from a forced MAFFT alignment against 15 references. The GatE helical window is 8.7% identical, which is background for forced alignments; the tail/tRNA-binding window is 13.7%.
   - The GatE domain boundaries are guessed ("~").
   - `05` labels METTH residue 252 as "Lys252", but it is a Val.
   - The catalytic GatD core and GatE cradle are clearly homologous. EV4, however, concerns three undetected domains, including the tRNA-contacting one, and this analysis cannot settle them.
7. **Overclaiming language** (REPORT, feedback text):
   - "STRONGLY SUPPORTED / COMPUTATIONALLY PROVED (~99%)": no probability model exists, and this is not a scientific statement;
   - "decisively refutes";
   - "Closed (Artifact Refuted)" and "Closed (Drift Refuted)";
   - "Confirmed (New Discovery)";
   - "Replicates individually in all 4 genomes". ERZ925373 has 2 CAG sites (p = 0.4) and ERZ21818090 has p = 0.014. Accurate wording: the same direction in all four, significant in three.

### Minor
8. **Two more endosymbiont controls need code 4.** *Nasuia* (NCBI `transl_table=4` in the downloaded GFF) and *Zinderia* also read UGA as Trp. Their top ORFs lengthen 327→467 and 390→611 aa under code 4 (s2). Only *Hodgkinia* was run with code 4. This costs sensitivity, not direction.
   - The AT-rich endosymbionts, the relevant comparison for a 29%-GC genome, contribute only 15 T100 CAG sites (0 E / 15 Q). Most control CAG sites come from GC-rich *Hodgkinia* and *Tremblaya*. Say so.
9. **The `scripts/02` docstring is wrong.** It says CAG, CAA, GAG and GAA are masked; only CAG and CAA are masked there. This doesn't affect the CAG-vs-CAA test, and nothing leaks into homolog selection, because both test codons are X. `scripts/03` masks all four, correctly.
10. **Fig. 1A shows E/(E+Q) = 96.2%, while the text gives 75.8%** (E over all 33 invariant sites). Label the denominator.
11. **The tRNA AU test checks the wrong hypothesis.** The constraints force all Gln tRNAs from all species to be monophyletic against all Glu tRNAs, which tests isoacceptor monophyly, not the origin of the clade CUG tRNA. Identity elements (1:72, 51:63) stay in the alignment. "Inconclusive" is the right label.
12. **The D-arm argument is real but weak.** The CUG tRNA's D-arm is 18/19 identical to tRNA(UUG). The next-best AP040136 tRNA reaches 15/19 (Cys), and both Glu tRNAs score ≤11/19. It is suggestive of Gln origin (or gene conversion between paralogs), but rests on a single 19-nt comparison. It is not replicated in other contigs, and the page's anticodon-masked classifiers favoured Glu. Call it suggestive, not "favoring".
13. **Tool settings ignore the shared Mac.** iqtree3 runs without `-nt`, and DIAMOND uses 14–16 threads.

## Answers to the brief's points
1. **Core test: sound.**
   - No leakage: CAG and CAA are both masked to X.
   - T100 is not post hoc in effect, since every threshold is significant.
   - It replicates in direction in all 4 sequences and is significant in 3.
   - The contigs are not "genomes"; purity was not assessed; clade membership is plausible but undemonstrated.
2. **Controls:**
   - Same `analyze_genome()` for all 24 genomes.
   - *Hodgkinia* got code 4, but *Nasuia* and *Zinderia* also needed it.
   - 5 of the 14 "archaeal" controls are bacteria.
   - The conclusion still holds; the labels and claims need fixing.
3. **Exchange matrix:** the counts are real and the direction survives a gene bootstrap. The "drift refuted / 1-step vs 2-step" reading and the O/E values are not supported or reproducible, and the Fitch null is hidden. GC3 is untested.
4. **tRNA:** the AP040136 and ERZ28654971 pairs are correct; the AP040136 CUG tRNA is missing from Table S2; the control counts are inflated by duplicates and mis-parses. "New discovery" is false; it is a replication of the page.
5. **tRNA origin:** inconclusive. The D-arm hint is modest.
6. **GatDE:** catalytic GatD motifs are conserved. Domain presence for the helical and tail domains is not shown; an HMM or profile search is needed.
7. **Novelty and literature:**
   - The page already has the masked-DIAMOND test, G1:C72, G51:C63, A1 in UUG, the close-relative exchange test, and the elongation-factor follow-up.
   - PubMed finds only Harada et al. 2026 for *Sukunaarchaeum* (Curr Biol 36:5555, doi 10.1016/j.cub.2026.09.042). Its abstract mentions no code change, and GenBank annotates AP040136 with `transl_table=11`.
   - A quick web search found no prior report of CAG reassignment.
   - **Genuinely new in Antigravity's work:** the six <250 kb endosymbiont controls, the strict T100 version, and the clade-internal co-alignment pattern (as corroboration).
8. **Verdict:** C as submitted; B after the fixes below.

## Exact fix list
**Text only (no compute):**
- F1. Replace the verdict with "Supported: independent replication of the CAG→Glu codon-meaning signal plus new <250 kb controls; mechanism untested." Delete "computationally proved (~99%)", "decisive(ly)", "Closed", "Refuted" and "New Discovery".
- F2. Present G1:C72 and G51:C63 as a replication of the conjecture page (14/14, 13/14), with n = 2 here. Drop "confirming Follow-up #1" and "8/8 = 100%"; cite the page's 15 of 64 Gln tRNAs carrying G51:C63.
- F3. Exchange test, either option:
  - (a) remove it;
  - (b) recast it as a descriptive clade-internal co-alignment, giving the divergence (30–34% identity), the gene-bootstrap CIs above and the Fitch null result. Drop the O/E values and the "1-step vs 2-step" and "drift cannot" sentences. Fix the top-5 sentence.
- F4. Controls: say "9 archaea + 5 bacteria" and name them. Fix "6/14 standard-code archaea" by giving its threshold and noting 2 of the 6 are bacteria. Report the 0.037/0.016 figure at its own threshold. Delete the GC3 and "explains 3/24" claims unless the GC3 test is run (R7).
- F5. Write "AP040136 plus single metagenomic contigs of 160, 117 and 59 kb". State the selection rule and that clade membership is not independently verified (until R3).
- F6. Replicates: write "the same direction in all 4, significant in 3; ERZ925373 uninformative (2 CAG sites)".
- F7. Report T80, T90 and T100 side by side; note T80 is Anthropic's preset criterion. Correct the pooled p to 1.5e-17 and state that site-level p-values assume independence.
- F8. Add the anti-drift statement: 1 CAG at Gln-invariant sites observed vs about 29 expected (T100); 3 vs about 48 (T80).
- F9. Figure: in 1A, label E/(E+Q) or show 25/33. In 1B, remove or compute in code. In 1C, use "sequence length" and mark contigs.
- F10. GatDE: delete "all major structural domains present / Closed". Give the window identities, including the helical 8.7%, and say Pfam was not run.
- F11. Rewrite ANTHROPIC_FEEDBACK.txt to match F1–F10.

**Short reruns (Phase 2, all light, no download over ~1 GB):**
- R1. Rerun `02` with code 4 for *Nasuia* and *Zinderia*, saving a per-site table (genome, ORF, position, codon, homolog residues).
- R2. Run a gene-level bootstrap of the core T80/T100 test, and an ortholog-collapsed count (each orthologous site counted once across the clade), to replace the pseudo-replicated Fisher p-values.
- R3. Check clade membership by placing the three contigs on a concatenated ribosomal-protein tree with AP040136, the local archaeal and DPANN controls and Swiss-Prot references. Also check whether they are the conjecture page's relative contigs.
- R4. Re-call all Gln/Glu tRNAs in all 24 genomes with tRNAscan-SE (archaeal mode) or Infernal (RF00005 / tRNA CM; small install), assigning Sprinzl numbers with cmalign. Rebuild Table S2, including AP040136 t0070.
- R5. For GatDE, run hmmscan with the relevant Pfam HMMs fetched individually from InterPro (KB each): GatB_N, GatB_Yqey, GAD, Asparaginase, Asparaginase_C and the GatD N-terminal domain. Run it on the AP040136 and ERZ GatD/GatE sequences and report domain i-E-values below the gathering threshold. Foldseek against 2D6F is optional and heavier.
- R6. Archive the missing 03b code, or drop it. Do not publish hand-typed O/E values.
- R7 (optional). Test GC3 by computing GC3 and the Gln vs Glu third-position asymmetry per control, then correlating it with the drift ratio. Otherwise drop the claim.
