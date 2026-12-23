#!/usr/bin/env bash
# All scratch files are local to this copy of the distribution.
set -euo pipefail
cd -- "$(dirname -- "$0")"
export LC_ALL=C PYTHONDONTWRITEBYTECODE=1
ulimit -c 0
mkdir -p work/tmp
export TMPDIR="$PWD/work/tmp"
folder=$(mktemp -d "$TMPDIR/test.XXXXXX")
mode="${1:-standard}"
flags=(-std=c++17 -O3 -fno-fast-math -ffp-contract=off -Wall -Wextra)
case "$mode" in
  directed) flags+=(-DDIRECTED -frounding-math) ;;
  standard) ;;
  regenerate) ;;
  *) echo "Use bash rerun.sh [standard|directed|regenerate]" >&2; exit 1 ;;
esac
echo "Mode $mode"
"${CXX:-g++}" --version | head -n 1
for name in positive left negative; do
  echo "Verifying $name"
  "${CXX:-g++}" "${flags[@]}" "proof/$name.cpp" -o "$folder/$name"
  if [ "$mode" = regenerate ]; then
    "$folder/$name" build "$folder/$name.tree"
    "$folder/$name" check "$folder/$name.tree"
    echo "Alternative validated tree in $folder/$name.tree"
  else
    "$folder/$name" check "proof/$name.tree"
  fi
done
echo 'All three contact certificates passed.'
