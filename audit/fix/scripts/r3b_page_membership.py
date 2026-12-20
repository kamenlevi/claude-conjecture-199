#!/usr/bin/env python3
"""R3b. Are our three ERZ contigs among the relatives that the conjecture page itself lists?
Reads the locally retained copy of https://conjectures.claude.com/genome-gazing/199 (fetched 2026-12-20; not redistributed, see results/conjecture_page_199_provenance.md) and extracts every accession
named in its 'Inputs' paragraph, then compares with the accessions of our clade sequences. This is accession-level only:
the page does not publish contig names, so it cannot show that our contig is the SAME contig the page used."""
import html, json, re
from pathlib import Path
B = Path(__file__).resolve().parents[3]; R = B/"audit/fix/results"
_snap = R/"conjecture_page_199_snapshot_2026-12-20.html"
if not _snap.exists():
    raise SystemExit(f"{_snap.name} is not in {R}: the locally retained copy of the conjecture page is not redistributed with the repository. "
                     "This script needs it; its output (results/r3b_page_membership.json) is committed and the report builder reads that file.")
t = _snap.read_text()
t = re.sub(r"<script.*?</script>|<style.*?</style>", "", t, flags=re.S); t = html.unescape(re.sub(r"<[^>]+>", "\n", t))
inp = re.search(r"Inputs\s*(.*?)(?:Method|Outputs)", t, re.S).group(1)
accs = sorted(set(re.findall(r"ERZ\d+|GCA_\d+\.\d|SRR\d+|\b33\d{8}\b", inp)))
ours = {"ERZ28654971": "TARA scaffold_5", "ERZ21818090": "NODE_4 (Svalbard)", "ERZ925373": "k127_89846"}
res = dict(page_accessions=accs, n_relatives_page=int(re.search(r"The genomes of the (\w+) relatives", inp).group(1) if re.search(r"The genomes of the (\d+) relatives", inp) else -1) if False else None,
           ours_listed={k: (k in accs) for k in ours},
           page_marker_tree_claim=re.search(r"The ten genomes grouped with Sukunaarchaeum \(support ([\d.]+)\)", t).group(1),
           page_n_contigs=re.search(r"comprised (\d+) metagenome contigs", inp).group(1),
           page_ten_relatives_text=re.search(r"genomes of the (\w+) relatives", inp).group(1))
(R/"r3b_page_membership.json").write_text(json.dumps(res, indent=2)); print(json.dumps(res, indent=1))
