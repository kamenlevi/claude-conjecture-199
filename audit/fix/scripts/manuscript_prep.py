#!/usr/bin/env python3
"""Prepare REPORT_REVISED.md for pandoc without changing its content: only the dash counts of the pipe-table separator lines are rewritten,
so that pandoc (which takes relative column widths from them when a table is wider than the page) gives each column a width in proportion
to its text instead of equal widths. Usage: manuscript_prep.py in.md out.md"""
import math
import re
import sys

src, dst = sys.argv[1], sys.argv[2]
lines = open(src, encoding="utf-8").read().split("\n")


def cells(line):
    # split on | that is not escaped and not inside a code span
    out, cur, code, i = [], "", False, 0
    s = line.strip()
    s = s[1:] if s.startswith("|") else s
    s = s[:-1] if s.endswith("|") and not s.endswith("\\|") else s
    while i < len(s):
        c = s[i]
        if c == "`":
            code = not code
        if c == "\\" and i + 1 < len(s) and s[i + 1] == "|":
            cur += "\\|"; i += 2; continue
        if c == "|" and not code:
            out.append(cur); cur = ""
        else:
            cur += c
        i += 1
    out.append(cur)
    return out


out, i, n_tables, n_skipped = [], 0, 0, 0
while i < len(lines):
    if lines[i].startswith("|"):
        j = i
        while j < len(lines) and lines[j].startswith("|"):
            j += 1
        block = lines[i:j]
        rows = [cells(l) for l in block]
        sep = next((k for k, l in enumerate(block) if re.fullmatch(r"\|[\s:|-]+\|", l.strip())), None)
        ncol = len(rows[0])
        if sep is None or any(len(r) != ncol for r in rows):
            n_skipped += 1
            out.extend(block)
        else:
            body = [r for k, r in enumerate(rows) if k != sep]
            w = []
            floors, want = [], []
            for c in range(ncol):
                lens = [len(r[c].strip()) for r in body]
                words = [len(x) for r in rows if r is not rows[sep] for x in re.split(r"[\s/]+", r[c].replace("`", "").replace("*", "")) if x]
                floors.append(min(14, max(words)) + 2 if words else 5)       # a column must hold its longest word (header included)
                want.append(max(5, min(70, round(0.5 * max(lens) + 0.5 * (sum(lens) / len(lens))))))
            cap = 112 if ncol >= 8 else 108                                    # characters per line available to the whole table
            spare = max(0, cap - sum(floors))
            extra = [max(0, w_ - f_) for w_, f_ in zip(want, floors)]
            w = [f_ + (spare * e_ / sum(extra) if sum(extra) else 0) for f_, e_ in zip(floors, extra)]
            tot = sum(w)
            dashes = [max(3, round(100 * x / tot)) for x in w]
            new = []
            for k, l in enumerate(block):
                new.append("|" + "|".join("-" * d for d in dashes) + "|" if k == sep else l)
            out.extend(new)
            n_tables += 1
        i = j
    else:
        out.append(lines[i]); i += 1
open(dst, "w", encoding="utf-8").write("\n".join(out))
print(f"manuscript_prep: {n_tables} tables re-weighted, {n_skipped} left unchanged")
