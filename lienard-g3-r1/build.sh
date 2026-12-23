#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "$0")"
mkdir -p work/tmp work/build work/texmfvar
export LC_ALL=C TZ=UTC TMPDIR="$PWD/work/tmp" TEXMFVAR="$PWD/work/texmfvar"
export TEXMFCACHE="$TEXMFVAR" SOURCE_DATE_EPOCH=1797984000
ulimit -c 0
for pass in 1 2 3; do
  pdflatex -interaction=nonstopmode -halt-on-error -file-line-error \
    -no-shell-escape -output-directory=work/build main.tex >"work/build/pass-$pass.txt" || {
       tail -30 "work/build/pass-$pass.txt"
       exit 1
    }
done
grep -E 'Warning|Overfull|Underfull|Output written' work/build/main.log || true
cp work/build/main.pdf main.pdf
sha256sum main.pdf
