"""Parse the covers independently of the interval code, using exact endpoints.

Each tree encodes subdivisions of a rectangle. Its internal nodes are
coordinate letters. Its leaves contain mesh exponents, never verdicts.
The C++ programs prove all inequalities, including any inner subdivisions.
"""
from collections import Counter
from fractions import Fraction as F
from pathlib import Path

if not __debug__:
    raise RuntimeError("Run Python without -O")

ROOT = Path(__file__).resolve().parents[1]
P = ROOT / "proof"
A = ROOT / "prior/analytic-round/checks"
H = (F(99, 16), F(48))
half = F(1, 2)


def bands(interval, height):
    a, b = map(F, interval)
    while a < b:
        yield a, min(a + half, b), *map(F, height)
        a += half


def area(box):
    a, b, c, d = box
    return (b - a) * (d - c)


def verify(path, axes, rows, claimed):
    raw = path.read_bytes()
    assert raw.endswith(b"\n")
    lines = raw.decode("ascii").splitlines()
    assert len(lines) == len(rows)
    meshes, leaves, depths = Counter(), [], []
    for line, roots in zip(lines, rows):
        cursor = iter(line)
        before = sum(meshes.values())
        maxdepth = 0

        def check(box, depth=0):
            nonlocal maxdepth
            assert all(F.from_float(float(t)) == t for t in box)
            assert depth < 40 and area(box) > 0
            s = next(cursor)
            if s in "012345678":
                meshes[int(s)] += 1
                maxdepth = max(maxdepth, depth)
                return area(box)
            assert s in axes
            i = 2 * axes.index(s)
            l, r = list(box), list(box)
            r[i] = l[i+1] = (box[i] + box[i+1]) / 2
            assert box[i] < r[i] < box[i+1]
            return check(l, depth + 1) + check(r, depth + 1)

        for box in roots:
            assert check(box) == area(box)
        assert next(cursor, None) is None
        leaves.append(sum(meshes.values()) - before)
        depths.append(maxdepth)
    assert sum(leaves) == claimed, leaves
    print(f"{path.name}  {len(lines)} lines, {sum(leaves)} leaves, "
          f"maximum depth {max(depths)}, mesh frequencies {dict(sorted(meshes.items()))}")
    if len(lines) <= 9:
        print("    Leaves in order", *leaves)
    return sum(leaves)


def rectangles(items):
    return [[tuple(map(F, item))] for item in items]


def run():
    right_count = 0
    for name, lo, hi, counts in [("positive", -8, 4, 6611), ("negative", -38, 3, 97666)]:
        right_count += verify(P / (name + ".tree"), "xh",
                              [[item] for item in bands((lo, hi), H)], counts)

    left = [(-4, -2, *H), (-2, 2, H[0], 10), (-2, 1.5, 10, 13),
            (-2, 1.5, 13, 48), (1.5, 2, 10, 48),
            (2, 2.25, *H), (2, 2.25, *H), (2.25, 8, *H), (2.25, 8, *H)]
    total = right_count + verify(P / "left.tree", "xh",
                                 [list(bands(row[:2], row[2:])) for row in left], 11668)
    print("Three contact tests", total)

    axis = [(-2.5, 4, 0, 1), (-2.5, 4, 1, 1.75), (-2.5, 4, 1.75, 2),
            (-2.5, 2.5, 2, 2.25), (2.5, 4, 2, 2.25), (-2.5, 4, 2, 2.25)]
    total = verify(P / "boundary/axis.tree", "xa", rectangles(axis), 14365)
    for name, a, b, l, u, nl in [("intermediate", 10.5, 4.5, F(1, 128), F(43, 2048), 963),
                                ("section", 9, 4.25, 0, F(1, 128), 172)]:
        rows = rectangles([(i, j, l, u) for i, j in [(-a, -1), (-1, 4), (-b, 4), (-4, b)]])
        total += verify(A / (name + ".tree"), "xh" if name == "intermediate" else "x", rows, nl)
    print("Three boundary tests", total)
    print("All outer covers verified exactly. Inner weights and signs require C++ replay.")


if __name__ == "__main__":
    run()
