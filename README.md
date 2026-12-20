# Testing Claude Conjecture #199: do *Sukunaarchaeum* and relatives read CAG as glutamate?

**Author:** Kamen Petrov Levi (independent researcher) · kamenlevi@gmail.com · ORCID [0009-0003-1626-5919](https://orcid.org/0009-0003-1626-5919)
**Conjecture:** [Claude Conjectures #199](https://conjectures.claude.com/genome-gazing/199), *"Some archaea with extremely small genomes may translate the glutamine codon CAG mainly as glutamate"* (the conjecture page's title; this repository concerns its *Sukunaarchaeum* clade)
**Archive:** [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25463002.svg)](https://doi.org/10.5281/zenodo.25463002) (code and data, concept DOI: always resolves to the latest version)
**Preprint:** Levi KP (2026). Zenodo. [doi:10.5281/zenodo.25463413](https://doi.org/10.5281/zenodo.25463413)
**Paper:** [`manuscript/manuscript.pdf`](manuscript/manuscript.pdf) (the report below as a PDF; layout only)
**Report:** [`audit/fix/REPORT_REVISED.md`](audit/fix/REPORT_REVISED.md) (the only write-up of this project that should be cited; revised after an independent audit)
**Superseded:** the first-pass `REPORT.md`, `ANTHROPIC_FEEDBACK.txt` and `figures/Fig1_*` are archived, unchanged, in `original_antigravity_superseded/`. They contain claims that the audit withdrew (listed in section 8 of the revised report) and are kept only for provenance.

## Results in brief

This is an independent **re-analysis** of the conjecture page's alignment signal on the same published genome (AP040136) and on contigs selected from the page's ENA analyses (whose identity with the page's own contigs cannot be confirmed), with a different reference-protein set and independently written code; it is not a replication on new data, and it does not test the mechanism.

| Claim | Evidence | Status |
|---|---|---|
| CAG sits at conserved glutamate, not glutamine, sites in the *Sukunaarchaeum* clade, while CAA sits at glutamine | Published genome AP040136 alone, T80 (page's 80% rule): CAG 22 E / 2 Q against CAA 14 E / 71 Q; one-sided gene-stratified exact p = 1.3e-6 (T80), 2.3e-4 (T90), 8.1e-4 (T100); the worst case after removing any three informative ORFs is 0.0021, 0.017 and 0.044 (the T80 result holds in every ORF-level variant; T100 is marginal). Four sequences pooled, T100: CAG 25 E / 1 Q against CAA 14 E / 111 Q; one-sided gene-stratified p = 9.1e-10, odds-ratio CI 50-604 | **Consistent with** CAG read mainly as glutamate; supported at the level of codon meaning inferred from alignments |
| The signal is not what drift would give | CAG expected at Gln-conserved sites if it still meant Gln: 29.1; observed 1 (T100, p = 6.1e-14); AP040136 alone 1 observed against 10.3 expected at 46 Q-called sites (p = 1.2e-4); controls observed/expected 1.04-1.23 by group | **Consistent with**; a second view of the same observation, not an independent line of evidence (it uses the same CAG-at-Gln sites), and it assumes the genome-wide CAG/(CAG+CAA) share is a fair expectation for Gln sites (also shown per genome and per alignment column) |
| Not explained by small or low-GC genomes (the page's own limitation, that the lineage's genomes are smaller than any control, stands) | Six endosymbionts (code 4 corrected) and 12 control genomes with GC at or below the clade's maximum (7 of them bacteria; GC 13.5%-32.3%): CAG at Glu in 18 E / 879 Q (T100) | **Consistent with** (exploratory control; mostly a site-level re-analysis of the page's own controls plus six endosymbiont genomes, which alone have little power) |
| Three metagenome contigs belong to the clade | Ribosomal-protein tree places them with AP040136 (UFBoot 100) but all four sequences sit on the longest branches | **Not demonstrated** (the main claim does not depend on it) |
| tRNA(CUG) identity elements | Two clade genes G1:C72 / G51:C63, as the page already reports; origin of the gene unresolved | **Re-checked**, not new |
| GatD/GatE divergence | Catalytic domains pass Pfam gathering thresholds; four of six reference domains not detected | **Open** |
| "Decisive" exchange test, "computationally proved ~99%", GC3 explanation of drift-ratio hits | | **Withdrawn** (report section 8) |
| CAG is *translated* as Glu | Alignments cannot show this, as the page also notes | **Not tested**: needs mass spectrometry of the proteins (peptides with Glu at CAG-encoded positions, Gln at CAA-encoded positions) |

## Repository layout

```
audit/fix/REPORT_REVISED.md           revised report (data-derived numbers written by scripts; see numbers_used.json)
audit/fix/ANTHROPIC_FEEDBACK_REVISED.txt   text for the conjecture page's feedback form (not sent)
audit/fix/FIX_LOG.md                  what the audit asked for and what was done
audit/fix/scripts/                    revised pipeline r0-r9, figure, report builder, text lint
audit/fix/results/, tables/, figures/ outputs of the revised pipeline (Fig1_revised, TableS1-S3, tests_registry)
manuscript/                           manuscript.pdf and manuscript.tex: layout-only conversion of audit/fix/REPORT_REVISED.md for the Zenodo preprint (built by audit/fix/scripts/build_manuscript.sh; needs pandoc and pdflatex)
audit/fix/results/conjecture_page_199_provenance.md  source, retrieval date, SHA-256 and short quotations of the conjecture page (the full saved copy is retained locally, not redistributed)
audit/fix/logs/                       hash manifests (original_manifest_sha256.txt: first-pass files at their first locations; original_manifest_sha256_archived.txt: the same hashes after the archive move), number check, run logs
audit/SCREENING_REVIEW_199.md         the independent screening review that triggered the revision
scripts/01-05                         original pipeline (Google Antigravity); 02 and 03 are imported by the revised scripts
data/                                 public input sequences used by the original pipeline (hashes in audit/fix/logs/)
results/, tables/                     original outputs (superseded where the revised report says so)
original_antigravity_superseded/      first-pass REPORT.md, ANTHROPIC_FEEDBACK.txt and figures/Fig1_* (moved here unchanged)
```

## Where each number comes from

| Report item | Script | Output |
|---|---|---|
| Per-site table, controls with corrected genetic code | `audit/fix/scripts/r0`, `r1`, `r1b` | `results/r1_persite.tsv.gz`, `tables/TableS1_codon_meaning_rerun.tsv` |
| Gene-level tests, anti-drift, control groups | `r2_gene_level_tests.py` | `results/r2_core_tests.tsv`, `r2_antidrift.tsv`, `r2_control_groups.tsv`, `tables/TableS3_core_tests_gene_level.tsv` |
| AP040136-only and contig-only tests, ORF-level sensitivity, residue breakdown, low-GC controls, per-genome anti-drift | `r8_robustness.py` | `results/r8_*.tsv`, `r8_summary.json` |
| Clade membership of the contigs, ribosomal-protein tree | `r3_clade_membership.py`, `r3b_page_membership.py` | `results/r3/` |
| tRNA re-call and identity elements | `r4_run_trnascan.sh`, `r4_parse_trnas.py`, `r4b_darm.py` | `tables/TableS2_trna_gln_glu_tRNAscanSE.tsv`, `results/trnascan/` |
| GatD/GatE Pfam search | `r5_gatde_hmm.py` | `results/r5/` |
| Clade-internal co-alignment, Fitch tests | `r6_exchange_descriptive.py` | `results/r6_exchange_descriptive.json` |
| GC3 and drift ratio | `r7_gc3_drift_test.py` | `results/r7_gc3_drift_*` |
| Number of tests | `r9_tests_registry.py` | `results/tests_registry.tsv` |
| Figure 1 | `fig1_revised.py` | `figures/Fig1_revised.png` |
| Report, feedback text, fix log, this README | `build_report.py` (templates in `audit/fix/templates/`), `check_text.py` | `audit/fix/REPORT_REVISED.md`, `numbers_used.json` |

## Reproducing

```bash
python3 -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt
```

External programs (versions used): DIAMOND 2.2.9, MAFFT 7.526, IQ-TREE 3.1.4 (single-core build), HMMER 3.4, Infernal 1.1.5, tRNAscan-SE 2.0.12, Python 3.14.7 with Biopython 1.89, SciPy 1.18.1, pandas 3.1.2, NumPy 2.5.5, matplotlib 3.11.2. DIAMOND, MAFFT, IQ-TREE 3 and HMMER 3 are on `PATH` (Homebrew or conda). Infernal 1.1.5 (eddylab.org/infernal) and tRNAscan-SE 2.0.12 (trna.ucsc.edu/tRNAscan-SE) were built from their official source releases into `audit/tools/local` (sources and binaries are not part of the repository):

```bash
# from the unpacked sources infernal-1.1.5 and tRNAscan-SE-2.0.12
./configure --prefix="$PWD/audit/tools/local" && make && make install
```

Inputs are public: the AP040136.1 genome (GenBank) and contigs from ENA analyses ERZ28654971, ERZ21818090 and ERZ925373; UniProt/Swiss-Prot reviewed archaeal entries plus six model bacteria; 20 control genomes (accessions in `tables/TableS1_codon_meaning_rerun.tsv`); Pfam HMMs from InterPro. `scripts/01*.py` fetch them; SHA-256 of the files used are in `audit/fix/logs/input_data_manifest_sha256.txt`. Original files are protected by `audit/fix/logs/original_manifest_sha256.txt`. Then, from the project root:

```bash
for s in r0_control_annotation r1_rerun_persite r1b_fidelity_and_code r2_gene_level_tests r3_clade_membership r3b_page_membership; do python3 audit/fix/scripts/$s.py; done
bash audit/fix/scripts/r4_run_trnascan.sh
for s in r4_parse_trnas r4b_darm r5_gatde_hmm r6_exchange_descriptive r7_gc3_drift_test r8_robustness r9_tests_registry fig1_revised build_report check_text; do python3 audit/fix/scripts/$s.py; done
bash audit/fix/scripts/build_manuscript.sh   # optional: manuscript/manuscript.pdf from the report (pandoc, pdflatex)
```

All revised scripts locate the project from their own path. The original scripts in `scripts/`, the files of the screening session (`audit/SCREENING_REVIEW_199.md`, `audit/screening/`; not edited) and of the final re-check (`audit/final_check/`) and the tool logs and verifier reports under `audit/fix/` still record absolute paths of the machine they were produced on. `requirements-lock.txt` gives the exact package versions that reproduce the reported numbers; `requirements.txt` gives minimum versions. Compute ran at low priority (`nice -n 15`); thread counts are set in each script.

## What the audit changed

The first version (Google Antigravity, Gemini) was reviewed by an independent Claude session (`audit/SCREENING_REVIEW_199.md`: C as submitted). The revision (`audit/fix/FIX_LOG.md`) replaced site-level p-values with gene-level tests, added an anti-drift expectation and low-GC controls, corrected the genetic code of two endosymbiont controls, re-called tRNAs and domains with standard tools, narrowed the claim to what does not depend on the metagenome contigs, counted the tests, and withdrew the exchange-test, "~99%", Closed-status, GC3 and tRNA "new discovery" claims.

## Licence, citation and AI disclosure

Code: MIT. Text, figures and tables: CC BY 4.0 (`LICENSE`). Cite the preprint, Levi KP (2026), Zenodo, doi:[10.5281/zenodo.25463413](https://doi.org/10.5281/zenodo.25463413), or this repository: Levi KP (2026), Zenodo, doi:[10.5281/zenodo.25463002](https://doi.org/10.5281/zenodo.25463002) (`CITATION.cff`). AI use is described in `AI_DISCLOSURE.md`: Google Antigravity (Gemini) wrote the original pipeline; Anthropic Claude (Claude Code) audited it and wrote the revised analyses and text; both under the author's direction; the author is responsible for the content.
