#!/usr/bin/env bash
set -euo pipefail

DIR="$(cd "$(dirname "$0")" && pwd)"
TEX="$DIR/DoO_Project_Overview.tex"

# Use optional date arg ($1), otherwise extract \DocDate from the .tex file
if [[ $# -ge 1 ]]; then
  DATE="$1"
else
  DATE="$(sed -n 's/^\\newcommand{\\DocDate}{\([^}]*\)}.*/\1/p' "$TEX" | head -n 1)"
fi

OUT_BASE="${DATE}_DoO_Project_Overview"
PDFLATEX="/Library/TeX/texbin/pdflatex"

cd "$DIR"
for pass in 1 2; do
  if ! "$PDFLATEX" -interaction=nonstopmode -halt-on-error -jobname="$OUT_BASE" "$TEX" >"${OUT_BASE}.build.log" 2>&1; then
    tail -n 30 "${OUT_BASE}.build.log"
    exit 1
  fi
done
rm -f "${OUT_BASE}.aux" "${OUT_BASE}.log" "${OUT_BASE}.out" "${OUT_BASE}.toc" "${OUT_BASE}.build.log"

echo "Built: $DIR/${OUT_BASE}.pdf"
