#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "$0")"
ulimit -c 0
export LC_ALL=C PYTHONDONTWRITEBYTECODE=1
mkdir -p work/tmp
export TMPDIR="$PWD/work/tmp"
mode="${1:-full}"
case "$mode" in full|exact|quartic|companion|boundary|contacts) ;; *) echo 'Use full, exact, quartic, companion, boundary, or contacts' >&2; exit 2;; esac
sha256sum --strict --quiet -c MANIFEST.sha256
sha256sum --strict --quiet -c checks/certificates.sha256
if [[ $mode = full || $mode = exact ]]; then
  python3 -B proof/se9.py
  if [[ $mode = full ]]; then python3 -B proof/zero_face.py --replay; else python3 -B proof/zero_face.py; fi
  python3 -B proof/identities.py
  python3 -B proof/constants.py
  python3 -B proof/margins.py
  python3 -B proof/trees.py
  python3 -B verify/src/identities.py
  python3 -B prior/analytic-round/src/algebra.py
fi
if [[ $mode = full || $mode = quartic ]]; then
  bash verify/verify.sh
  bash verify/replay.sh
  python3 -B proof/m1_mesh.py --tables verify/work
fi
if [[ $mode = full || $mode = companion ]]; then bash prior/sextic-round/verify.sh; fi
if [[ $mode = full || $mode = boundary ]]; then bash boundary.sh standard; bash boundary.sh directed; fi
if [[ $mode = full || $mode = contacts ]]; then bash rerun.sh standard; bash rerun.sh directed; fi
echo "Selected certificate checks completed: $mode."
