#!/usr/bin/env bash
# Use the companion trees with cell-by-cell signed quadrature.
set -euo pipefail
cd -- "$(dirname -- "$0")"
export LC_ALL=C PYTHONDONTWRITEBYTECODE=1
ulimit -c 0
mkdir -p work/tmp
export TMPDIR="$PWD/work/tmp"
folder=$(mktemp -d "$TMPDIR/boundary.XXXXXX")
mode="${1:-standard}"
flags=(-std=c++17 -O3 -fno-fast-math -ffp-contract=off -Wall -Wextra)
case "$mode" in
  directed) flags+=(-DDIRECTED -frounding-math) ;;
  standard) ;;
  regenerate) ;;
  *) echo "Use bash boundary.sh [standard|directed|regenerate]" >&2; exit 1 ;;
esac
echo "Mode $mode"
"${CXX:-g++}" --version | head -n 1
python3 -B prior/analytic-round/src/algebra.py > "$folder/algebra.txt"
cmp prior/analytic-round/checks/algebra.txt "$folder/algebra.txt"
cat "$folder/algebra.txt"
for name in section intermediate axis; do
  echo "Verifying $name"
  "${CXX:-g++}" "${flags[@]}" "proof/boundary/$name.cpp" -o "$folder/$name"
  tree="prior/analytic-round/checks/$name.tree"
  if [ -f "proof/boundary/$name.tree" ]; then tree="proof/boundary/$name.tree"; fi
  if [ "$mode" = regenerate ]; then
    "$folder/$name" build "$folder/$name.tree"
    "$folder/$name" check "$folder/$name.tree"
    echo "Alternative validated tree in $folder/$name.tree"
  else
    "$folder/$name" check "$tree"
  fi
done
echo 'All cell-by-cell boundary tests passed.'
