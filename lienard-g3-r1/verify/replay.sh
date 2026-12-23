#!/bin/bash
set -euo pipefail
cd -- "$(dirname -- "$0")"
mkdir -p work/tmp work/directed
export TMPDIR="$PWD/work/tmp"
export LC_ALL=C
ulimit -c 0
gzip -dc checks/main-boxes.txt.gz > work/directed/original.txt
python3 src/check_cover.py work/directed/original.txt
sed -n '/^\/\/ monotone exp/,$p' src/interval.hpp > work/directed/transcendentals.inc
sed '1d;/^static long long visits=/,$d' src/quartic.cpp > work/directed/solver.inc
g++ --version | head -n 1
g++ -O3 -std=c++17 -fno-fast-math -frounding-math -ffp-contract=off \
    -Iwork/directed -Wall -Wextra src/replay.cpp -o work/directed/replay
work/directed/replay work/directed/original.txt work/directed/recomputed.txt
python3 src/check_cover.py work/directed/recomputed.txt
sha256sum work/directed/recomputed.txt
