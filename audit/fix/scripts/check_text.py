#!/usr/bin/env python3
"""Lint for the revised text: no unresolved placeholders, banned overclaim words only inside quotation marks or the withdrawal table,
every {{key}} used is in numbers_used.json, and numbers_used.json values appear in the rendered text."""
import json
import re
import sys
from pathlib import Path

F = Path(__file__).resolve().parents[1]
BANNED = ["computationally proved", "decisive", "decisively", "Closed", "Refuted", "New Discovery", "~99%", "confirmed across all"]
bad = 0
for name in ["REPORT_REVISED.md", "ANTHROPIC_FEEDBACK_REVISED.txt", "FIX_LOG.md", "../../README.md"]:
    t = (F / name).read_text()
    if "{{" in t or "}}" in t or "PENDING" in t:
        print(name, "UNRESOLVED placeholder or PENDING"); bad += 1
    for w in BANNED:
        for m in re.finditer(re.escape(w), t, flags=re.I):
            line = t[t.rfind("\n", 0, m.start()) + 1: t.find("\n", m.end())]
            inq = line.count('"') >= 2 and line.find('"') < (m.start() - (t.rfind("\n", 0, m.start()) + 1))
            if not (inq or line.startswith("|")):
                print(f"{name}: banned word outside quotes: {w!r} in: {line[:140]}"); bad += 1
used = json.loads((F / "numbers_used.json").read_text())
rep = (F / "REPORT_REVISED.md").read_text() + (F / "ANTHROPIC_FEEDBACK_REVISED.txt").read_text() + (F / "FIX_LOG.md").read_text() + (F / "../../README.md").read_text()
miss = [k for k, v in used.items() if v not in rep]
if miss:
    print("values not found in rendered text:", miss); bad += 1
if "XXXXXXXX" in (F / "ANTHROPIC_FEEDBACK_REVISED.txt").read_text():
    print("NOTE: a DOI placeholder (XXXXXXXX) remains in ANTHROPIC_FEEDBACK_REVISED.txt; replace it before the text is sent")
print("check_text:", "FAIL" if bad else "OK", f"({len(used)} keys used)")
sys.exit(1 if bad else 0)
