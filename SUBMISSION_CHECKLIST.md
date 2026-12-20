# Submission checklist for Conjecture #199

Status (2026-12-20): steps 1 and 3 done locally; committed to a local git repository only; nothing pushed, uploaded or sent. Steps 5-7 wait for the author's go-ahead.

1. **Done: archived the superseded first-pass files** (they contain withdrawn claims), moved unchanged, not deleted. The commands used were:
   ```bash
   mkdir original_antigravity_superseded
   mv REPORT.md ANTHROPIC_FEEDBACK.txt original_antigravity_superseded/
   mkdir original_antigravity_superseded/figures && mv figures/Fig1_* original_antigravity_superseded/figures/
   ```
   `original_antigravity_superseded/README.md` carries the one-line note. The hashes are unchanged: `audit/fix/logs/original_manifest_sha256_archived.txt` lists the same 268 hashes at the new paths and checks 268 of 268.
2. **Decide what to publish of `data/` and `audit/`.** `data/` is 68 MB of public sequences (fine for GitHub); `audit/downloads/` (1.4 GB of truncated zip files, unused) and `audit/tools/` (third-party sources and built binaries) must not be committed; the `.gitignore` in the project root already excludes them.
3. **Done: author details, licence and repository name** in `LICENSE`, `CITATION.cff` and `README.md`: the repository name `kamenlevi/claude-conjecture-199` is confirmed as the name the repository will have (spelled exactly so in `CITATION.cff`); the author's email and ORCID in the README are intentional, as in the author's other published projects; licence MIT for code and CC BY 4.0 for text, figures and tables.
4. Re-run `python3 audit/fix/scripts/build_report.py && python3 audit/fix/scripts/check_text.py`; both must finish without errors. The conjecture-page copy is not in the repository (it is git-ignored and retained locally); the build reads `audit/fix/results/page_facts_199.json` instead, and `r10_page_facts.py` and `r3b_page_membership.py`, which need the copy, stop with a message if it is absent. Check originals: `shasum -a 256 -c audit/fix/logs/original_manifest_sha256_archived.txt` (268 of 268 in this working folder, 267 of 268 in a fresh clone: the one missing entry is a git-ignored Python bytecode cache, `scripts/__pycache__/03_intraclade_substitution_test.cpython-314.pyc`; the first manifest, `original_manifest_sha256.txt`, records the pre-archive paths and now reports the four moved files as missing, as expected).
5. Create the GitHub repository and a release; Zenodo mints the code DOI from the release. Add the DOI to `CITATION.cff` and `README.md` and re-release only if needed.
6. Zenodo preprint: write it from `audit/fix/REPORT_REVISED.md` (the assessment, the claim without the contigs, the test count, the section on what is not shown). Cite the code DOI. Disclose AI use as in `AI_DISCLOSURE.md`.
7. Feedback on the conjecture page: paste the section of `audit/fix/ANTHROPIC_FEEDBACK_REVISED.txt` between the two marker lines, after steps 5 and 6. It is measured by `build_report.py` (the build stops above 3,900 characters; the form's cap is 4,000) and contains both DOI lines and the AI-use line. Replace the two `zenodo.XXXXXXXX` placeholders (same length as real DOI links), re-run `build_report.py` if the text changes, and re-read the length in the file's header. The text uses the author's voice ("I"); check it reads as intended.
