#!/usr/bin/env bash
# Builds manuscript/manuscript.pdf from audit/fix/REPORT_REVISED.md (format conversion only; the wording and numbers are those of the report).
# Needs pandoc and pdflatex. The title block (title, author, ORCID, date) is added here; the report text is not changed.
# Build files go to manuscript/build/ (git-ignored); manuscript/manuscript.tex and manuscript.pdf are the outputs.
set -euo pipefail
here="$(cd "$(dirname "$0")" && pwd)"
root="$(cd "$here/../../.." && pwd)"
report="$root/audit/fix/REPORT_REVISED.md"
out="$root/manuscript"
build="$out/build"
DATE="${MANUSCRIPT_DATE:-December 20, 2026}"
mkdir -p "$build"
title="$(sed -n '1s/^# //p' "$report")"
[ -n "$title" ] || { echo "no level-1 title on line 1 of $report" >&2; exit 1; }
python3 "$here/manuscript_prep.py" "$report" "$build/report_with_widths.md"
tail -n +2 "$build/report_with_widths.md" > "$build/report_body.md"   # the title becomes the title block
cat > "$build/title_block.yaml" <<YAML
title: "$title"
author:
  - "Kamen Petrov Levi^[Independent Researcher. ORCID: [0009-0003-1626-5919](https://orcid.org/0009-0003-1626-5919).]"
date: "$DATE"
YAML
export SOURCE_DATE_EPOCH=1797724800 FORCE_SOURCE_DATE=1                # 2026-12-20 00:00 UTC, so rebuilds give identical PDFs
pandoc "$build/report_body.md" -f markdown-implicit_figures -t latex -s \
  --shift-heading-level-by=-1 \
  --lua-filter="$here/manuscript_filter.lua" \
  --resource-path="$root/audit/fix" \
  -H "$here/manuscript_header.tex" \
  -V documentclass=article -V papersize=a4 -V fontsize=11pt -V geometry:margin=0.9in \
  -V colorlinks=true -V linkcolor='blue!60!black' -V urlcolor='blue!60!black' \
  --metadata-file="$build/title_block.yaml" \
  -o "$build/manuscript.tex"
( cd "$build" && for i in 1 2 3; do pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex > pdflatex_pass$i.log 2>&1 || { tail -30 pdflatex_pass$i.log; exit 1; }; done )
cp "$build/manuscript.pdf" "$out/manuscript.pdf"
cp "$build/manuscript.tex" "$out/manuscript.tex"
echo "overfull boxes: $(grep -c 'Overfull' "$build/manuscript.log" || true); underfull: $(grep -c 'Underfull' "$build/manuscript.log" || true)"
echo "wrote $out/manuscript.pdf ($(pdfinfo "$out/manuscript.pdf" 2>/dev/null | awk '/^Pages/ {print $2}') pages)"
