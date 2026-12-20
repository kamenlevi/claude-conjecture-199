#!/usr/bin/env python3
"""R10. Page facts, without redistributing the page.

Reads the locally retained copy of https://conjectures.claude.com/genome-gazing/199 (retrieved 2026-12-20) and writes
  results/page_facts_199.json              values the report takes from the page, which of our control genomes the page lists,
                                           and the short quotations the report relies on (each checked verbatim against the copy)
  results/conjecture_page_199_provenance.md  URL, retrieval date, SHA-256 of the copy, the same quotations
The copy itself is NOT part of the repository (it is a verbatim copy of someone else's page; it is in .gitignore). The report builder reads
only the two files above, so the report rebuilds without the copy; this script, and r3b_page_membership.py, need it and stop with a message if it is absent."""
import csv
import hashlib
import html
import json
import re
import sys
from pathlib import Path

B = Path(__file__).resolve().parents[3]
R = B / "audit/fix/results"
SNAP = R / "conjecture_page_199_snapshot_2026-12-20.html"
URL = "https://conjectures.claude.com/genome-gazing/199"
RETRIEVED = "2026-12-20"
if not SNAP.exists():
    sys.exit(f"The locally retained copy of the conjecture page ({SNAP.name}) is not in {R}. It is not redistributed with the repository. "
             f"The values read from it are committed in results/page_facts_199.json and the report rebuilds from that file. To regenerate it, "
             f"save {URL} as {SNAP.name} (the SHA-256 recorded in conjecture_page_199_provenance.md identifies the copy that was used) and rerun.")
raw = SNAP.read_bytes()
sha = hashlib.sha256(raw).hexdigest()
pg = raw.decode("utf-8", errors="ignore")
pg = re.sub(r"<script.*?</script>|<style.*?</style>", "", pg, flags=re.S)
pg = re.sub(r"\s+", " ", html.unescape(re.sub(r"<[^>]+>", " ", pg)))


def grab(pattern, n):
    m = re.search(pattern, pg)
    if not m:
        raise SystemExit(f"page pattern not found: {pattern}")
    return m.groups()[:n]


V = {}
V["page_sk_E"], V["page_sk_n"], V["page_sk_Q"] = grab(r"CAG aligned with glutamate at (\d+) of its (\d+) conserved sites and with glutamine at (\d+) \(unblinded test\)", 3)
V["page_rel_E"], V["page_rel_n"], V["page_rel_Q"] = grab(r"CAG aligned with glutamate at (\d+) of its (\d+) conserved sites and with glutamine at only (\d+)", 3)
V["page_trna_all"], = grab(r"G1:C72 in Sukunaarchaeum and in all (\d+) such genes", 1)
V["page_5163_clade"], V["page_5163_glu"], V["page_5163_gln_n"], V["page_5163_gln_tot"] = grab(
    r"(\w+) had the base pair G51:C63, which occurred in all (\d+) reference glutamate tRNAs but in only (\d+) of (\d+) glutamine tRNAs", 4)
V["page_5163_clade"] = {"Thirteen": "13"}.get(V["page_5163_clade"], V["page_5163_clade"])
V["page_au_n"], V["page_au_tot"] = grab(r"A1:U72 in ([\d,]+) of ([\d,]+) CAG-reading tRNA genes", 2)
V["page_exch_obs"], V["page_exch_exp"] = grab(r"found only (\d+) CAG-to-CAA exchanges, compared with (\d+) expected", 2)
assert "required at least three homologs and 80% agreement" in pg
V["page_t80_rule"] = "at least three homologs and 80% agreement"
V["page_sk_rule"], = grab(r"conserved sites required (ten reference genomes and 80% agreement)", 1)
V["page_gatde_undetected"] = grab(r"(\w+) GatDE domains found in every reference genome tested", 1)[0].lower()

# which of our genomes does the page name (accession search in the page text)
genomes = [r["genome"] for r in csv.DictReader(open(R / "r1_genome_stats.tsv"), delimiter="\t")]
on_page = {g: (g in pg) for g in genomes}

# short quotations the report relies on; each must occur verbatim in the page
QUOTES = [
    ("title", "Some archaea with extremely small genomes may translate the glutamine codon CAG mainly as glutamate", "page title (the conjecture)"),
    ("limit_translation", "Alignments alone do not show that CAG is translated as glutamate", "Limitations, supporting evidence; report section 10"),
    ("limit_genome_size", "Extreme genome reduction could still bias the method", "Limitations, controls; report section 10"),
    ("limit_blinding", "Two partly blinded analyses detected the CAG reassignment only after cutoffs were adjusted", "Limitations, controls; report section 10"),
    ("limit_trna", "could instead descend from a glutamate tRNA", "Limitations, tRNA; report sections 4 and 10"),
    ("limit_gatde", "Homology alone does not show that GatDE is active", "Limitations, GatDE; report sections 6 and 10"),
    ("unblinded", "(unblinded test)", "label of the page's Sukunaarchaeum test; report sections 1 and 10"),
    ("preset", "had preset criteria and followed an inspection of 14 sites", "page, Sukunaarchaeum test; report section 1"),
    ("contigs", "comprised 12 metagenome contigs, including at least two closed circles", "page, Inputs; report section 7"),
]
for k, q, _ in QUOTES:
    assert q in pg or q.replace("’", "'") in pg, f"quotation not found verbatim in the page copy: {k}"
facts = dict(source_url=URL, retrieved=RETRIEVED, copy_sha256=sha, copy_bytes=len(raw),
             copy_status="retained locally, not redistributed (verbatim copy of a third-party page; listed in .gitignore)",
             values=V, controls_on_page=on_page, quotations=[dict(key=k, text=q, used_in=u) for k, q, u in QUOTES])
(R / "page_facts_199.json").write_text(json.dumps(facts, indent=1, ensure_ascii=False))
md = [f"# Source of the statements about the conjecture page", "",
      f"* Page: {URL} (Claude Conjectures #199)", f"* Retrieved: {RETRIEVED}",
      f"* SHA-256 of the saved copy used: `{sha}` ({len(raw):,} bytes)",
      "* The copy itself is retained locally and is not redistributed: it is a verbatim copy of a third-party page.",
      "* Everything the report takes from the page is in `page_facts_199.json` (numbers read from the text, which of our genomes the page names, and the quotations below), written by `scripts/r10_page_facts.py` from the copy; the report builder reads only that file.", "",
      "Short quotations relied on (each checked verbatim against the copy by the script; attribution: the conjecture page, Anthropic):", ""]
md += [f"* \"{q}\" ({u})" for k, q, u in QUOTES]
(R / "conjecture_page_199_provenance.md").write_text("\n".join(md) + "\n")
print(json.dumps({k: facts[k] for k in ["copy_sha256", "values"]}, indent=1)[:600])
