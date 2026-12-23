#!/bin/bash
set -euo pipefail
cd -- "$(dirname -- "$0")"
mkdir -p work/tmp
export TMPDIR="$PWD/work/tmp"
export LC_ALL=C
ulimit -c 0
case "${1:-main}" in
  main) tag=main; extra=() ;;
  wider) tag=wider; extra=(-DEXTRA_PADDING) ;;
  *) echo "Use bash verify.sh [main|wider]" >&2; exit 2 ;;
esac
export BOX_OUTPUT="$PWD/work/$tag-boxes.txt"
: > "$BOX_OUTPUT"
exe="work/q-$tag"
g++ --version | head -n 1
g++ -std=c++17 -O3 -Wall -Wextra -fno-fast-math -ffp-contract=off "${extra[@]}" src/quartic.cpp -o "$exe"
for side in 1 2; do
  edges=(0 0.5 1 2 4 8 16 32 64 96 128)
  if [ "$side" = 1 ]; then
    edges+=(160 192)
  else
    edges+=(256 512 1024 2048 4096)
  fi
  for ((i=1; i<${#edges[@]}; i++)); do
    "$exe" "$side" "${edges[i-1]}" "${edges[i]}"
  done
done
python3 src/check_cover.py "$BOX_OUTPUT"
sha256sum "$BOX_OUTPUT" | sed "s|$PWD/work/||"
