"""Check §4.4 against both grid constructors and reproduce row 1466.

The driver uses the original mesh and bound functions. Python checks every
interval from the mesh against rational endpoint formulas. The equal-x control
is a diagnostic only. Use the two quartic scripts for the full certificate.
"""
import argparse
from collections import Counter
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory
import gzip
import os
import subprocess

if not __debug__:
    raise RuntimeError("Run with assertions enabled")

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "verify/src"
LEVELS = [64 << j for j in range(7)]


def node(i, n):
    t = Q(i, n)
    return 1 - 2*t*t if 2*i <= n else 1 - t


def verify_mesh(lines):
    for n in LEVELS:
        old = node(0, n)
        assert old == 1 and node(n//2, n) == Q(1, 2) and node(n, n) == 0
        for i in range(1, n+1):
            size, index, *data = next(lines).split()
            assert (int(size), int(index)) == (n, i)
            r0, r1, dl, du, pl, pu, wl, wu = [Q(float.fromhex(x)) for x in data]
            new = node(i, n)
            assert old > new
            assert r0 == 1 - old**2 and r1 == 1 - new**2 and r0 < r1
            assert dl <= r1-r0 <= du
            assert pl <= (r1-r0)/r1 <= pu
            # On [new, old], 2/sqrt(2-x^2) is increasing. Compare both
            # endpoint weights by squaring, so no approximation is needed.
            area = (2*(old-new))**2
            assert 0 < wl <= wu
            assert wl**2 * (2-new**2) <= area <= wu**2 * (2-old**2)
            old = new
    print("All", sum(LEVELS), "steps across", LEVELS, "passed.")
    print("Exact r endpoints, full step ranges, dr, dr/r_i and both extremal weights verified.")


def outward(q, upper):
    # Round outward to ten decimal places using rational arithmetic.
    scale = 10**10
    k = -((-q*scale)//1) if upper else (q*scale)//1
    return f"{'-' if k < 0 else ''}{abs(k)//scale}.{abs(k)%scale:010d}"


def mesh_text(source):
    start = source.index("std::vector<Step> mesh(int n)")
    return source[start:source.index("\n}", start)+2]


def check_tables(folder, unpacked, selected):
    """Cross-check both full run outputs, with the geometry fixed."""
    standard = (folder/"main-boxes.txt").read_bytes()
    directed = (folder/"directed/recomputed.txt").read_bytes()
    assert standard == unpacked == (folder/"directed/original.txt").read_bytes()
    print("Regenerated table and decompressed archive identical", sha256(standard).hexdigest())
    print("Directed replay table", sha256(directed).hexdigest())
    counts, sizes = Counter(), Counter()
    seam = face = 0
    pairs = zip(standard.decode().splitlines(), directed.decode().splitlines(), strict=True)
    for i, (a, b) in enumerate(pairs, 1):
        row, replay = a.split(), b.split()
        assert row[:7] == replay[:7]
        side, c0, c1, lo, hi, n, kind = row[:7]
        counts[side, kind] += 1
        sizes[int(n)] += 1
        on_seam = float.fromhex(lo) <= 0.75 <= float.fromhex(hi)
        seam += on_seam
        face += float.fromhex(c0) == 0
        for mode, fields in (("standard", row), ("directed", replay)):
            vl, vh, jl, jh = map(float.fromhex, fields[7:])
            assert vl <= vh and jl <= jh
            if kind == "I":
                assert vl > 0 or vh < 0
            else:
                assert kind == "D" and (jl > 0 if side == "1" else jh < 0)
            if on_seam:
                assert vh < 0
            if i == 1466:
                assert fields[7:] == selected[mode]
    assert counts == {("1","I"):5028, ("1","D"):2301, ("2","I"):1765, ("2","D"):1098}
    assert seam == 105 and face == 74
    print("Both full tables match row 1466 from the isolated test, including all four endpoints.")
    print("All 10192 rows agree on rectangle, closed box, step count and decision type.")
    print("Table 1", dict(sorted(counts.items())), "mesh counts", dict(sorted(sizes.items())))
    print("Both modes give I<0 on all", seam, "boxes meeting b_0=3/4.", face, "boxes meet C=0.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--tables", type=Path, help="verify/work after the two complete quartic runs")
    args = parser.parse_args()
    selected = {}
    formula = (ROOT/"tex/quartic.tex").read_text()
    for token in (r"N_j=64\cdot2^j", r"j=0,\ldots,6", r"\xi_i=\frac{i}{N_j}",
                  r"1-2\xi_i^2,&0\le\xi_i\le1/2", r"1-\xi_i,&1/2<\xi_i\le1",
                  r"r_i=1-x_i^2", r"0\le i\le N_j", r"x_{i-1}-x_i",
                  r"2/\sqrt{2-x^2}", r"[x_i,x_{i-1}]", r"\ref{sec:rows}"):
        assert token in formula, token
    assert "equal dyadic steps" not in formula
    appendix = (ROOT/"tex/legacy.tex").read_text()
    for token in (r"x=1-2\xi^2", r"0\le\xi\le1/2", r"x=1-\xi",
                  r"1/2\le\xi\le1", r"\xi=i/(64\cdot2^j)", r"0\le j\le6"):
        assert token in appendix, token
    quartic = (SRC/"quartic.cpp").read_text()
    sextic = (ROOT/"prior/sextic-round/src/sextic.cpp").read_text()
    assert mesh_text(quartic) == mesh_text(sextic)
    print("Sections 4.4 and B.2 checked. Both branches give x=1/2 at xi=1/2.")
    print("Identical mesh functions in quartic.cpp and sextic.cpp.")
    print("First x width at n=64", 1-node(1, 64), "versus", Q(1,64), "in the control.")
    unpacked = gzip.decompress((ROOT/"verify/checks/main-boxes.txt.gz").read_bytes())
    assert sha256(unpacked).hexdigest() == "b43a1229802788cfe9da515f81d6601f7ae57aa2f2b8f5416ab8d2da0756a8ad"
    rows = unpacked.decode("ascii").splitlines()
    assert len(rows) == 10192 and {int(row.split()[5]) for row in rows} <= set(LEVELS)
    raw = rows[1466-1]
    print("Archived row 1466 (one-based)", raw)
    print("side 1, C=[3,4], b_0=[9/32,39/128], 64 steps, value test I.")
    work = ROOT/"work/tmp"
    work.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=work) as tmp:
        path = Path(tmp)
        # Follow verify/replay.sh to compile the original solver unchanged.
        (path/"solver.inc").write_text(quartic.split("\n",1)[1].split("static long long visits=")[0])
        interval = (SRC/"interval.hpp").read_text()
        (path/"transcendentals.inc").write_text(interval[interval.index("// monotone exp"):])
        env = dict(os.environ, LC_ALL="C", TMPDIR=tmp)
        for mode in ("standard", "directed"):
            extra = ["-DM1_DIRECTED", "-frounding-math"] if mode == "directed" else []
            flags = ["-std=c++17", "-O3", "-Wall", "-Wextra", "-fno-fast-math",
                     "-ffp-contract=off", *extra]
            print(mode, *flags)
            exe = path/"check"
            subprocess.run(["g++", *flags, "-I", str(SRC), "-I", tmp,
                            str(ROOT/"proof/m1_mesh.cpp"), "-o", str(exe)], env=env, check=True)
            result = subprocess.check_output([str(exe)], input=raw+"\n", env=env, text=True)
            lines = iter(result.splitlines())
            verify_mesh(lines)
            for kind in ("piecewise", "uniform"):
                tag, *values = next(lines).split()
                assert tag == kind
                a,b,c,d = [Q(float.fromhex(v)) for v in values]
                assert a <= b and c <= d
                if kind == "piecewise":
                    assert a > 0
                    selected[mode] = values
                    if mode == "standard":
                        assert values == raw.split()[7:]
                else:
                    assert a <= 0 <= b and c <= 0 <= d
                print(kind, *values)
                print(f"I in [{outward(a,False)}, {outward(b,True)}], "
                      f"J in [{outward(c,False)}, {outward(d,True)}]")
            assert not list(lines)
    print("Both modes exclude zero by I>0 for the recorded mesh.")
    print("Both uniform-x control intervals contain zero. No conclusion about a zero follows.")
    if args.tables is not None:
        check_tables(args.tables, unpacked, selected)


if __name__ == "__main__":
    main()
