# AI disclosure

Two AI systems were used for this project, under the direction of the author (Kamen Petrov Levi). The author directed the work and takes responsibility for the content.

| System | What it did |
|---|---|
| Google Antigravity (Gemini; model version not recorded) | Wrote the first-pass pipeline (`scripts/01`-`05`), the first outputs in `results/`, `tables/` and `figures/`, and the first `REPORT.md` and `ANTHROPIC_FEEDBACK.txt` (the last three, with the figure, are archived in `original_antigravity_superseded/`). These are kept unchanged and are superseded. |
| Anthropic Claude (Claude Code; the revision session ran on Claude Sonnet 5.5, December 2026) | Screened the first-pass work in an independent review (`audit/SCREENING_REVIEW_199.md`), then, in separate sessions, wrote and ran the revised analyses and text in `audit/fix/` (scripts r0-r9, tables, figure, report, feedback text, fix log). Separate Claude subagents then recomputed the numbers from the source tables (`audit/fix/logs/number_check_report.md`) and re-verified the revised files adversarially in three passes (`audit/fix/logs/verifier_pass2.md`, `verifier_pass3.md`, `verifier_pass4.md`); they are the same model family as the revision session, so they are checks by separate instances, not by a different system. Model identifiers of the screening-review session and of the subagents were not recorded in the files. |

The conjecture itself is published by Anthropic on its "Claude Conjectures" site. "Independent" in this repository therefore means independent of the conjecture page's own analysis and code; it does not mean independent of the Claude model family, which was also used here for the audit and revision.

How the text is kept faithful to the data: the data-derived numbers in tables and results statements of `audit/fix/REPORT_REVISED.md`, `ANTHROPIC_FEEDBACK_REVISED.txt`, `FIX_LOG.md` and `README.md` are written by `audit/fix/scripts/build_report.py` from files produced by the analysis scripts, and `check_text.py` fails the build if a placeholder is unresolved, a withdrawn claim's wording appears outside a quotation, or a recorded number is missing from the text. The original files were never edited; their SHA-256 hashes are in `audit/fix/logs/original_manifest_sha256.txt`.

No wet-lab work or new sequencing was done. All sequences are public (see `README.md`). The page text of the conjecture was read from a saved copy retained locally and not redistributed; its source, retrieval date, SHA-256 and the short quotations relied on are in `audit/fix/results/conjecture_page_199_provenance.md`, and the values taken from it in `page_facts_199.json`.
