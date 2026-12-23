"""Exact checks for the upper-contact boundary in Sections 5 and 8.

The algebra tests the predicates. The tree slices test coverage only.
Use the original C++ replays for the inequalities on the closed boxes.
"""
from fractions import Fraction as F
from math import factorial
from pathlib import Path

import sympy as sp
from trees import H as HEIGHT, bands

if not __debug__:
    raise RuntimeError("Run with assertions enabled")

HERE = Path(__file__).resolve().parent


def predicates():
    r, H = sp.symbols("r H", real=True)
    q = r * (1 - r / H)
    edge = q.subs(H, r + 8)
    assert sp.cancel(edge - 4 - 4 * (r - 8) / (r + 8)) == 0
    assert sp.cancel(8 - edge - 64 / (r + 8)) == 0
    eligible = sp.reduce_inequalities([r > 4, edge < 4], r).as_set()
    excluded = sp.reduce_inequalities([r > 4, edge >= 4], r).as_set()
    assert eligible == sp.Interval.open(4, 8)
    assert excluded == sp.Interval(8, sp.oo)
    print("H-r=8, r>4: (8.2) on (4,8), upper exclusion on [8,infinity), before H<48.")
    print("8-q=64/(r+8)>0 here. The lower threshold is different.")

    # Both offsets nonnegative. Equality in q >= 4 occurs only at u=v=0.
    u, v = sp.symbols("u v", nonnegative=True)
    gap = (H * (q - 4)).subs({r: 8 + u, H: 16 + u + v})
    assert sp.expand(sp.cancel(gap) - (4*u + 4*v + u*v)) == 0
    print("r=8+u, H-r=8+v: H(q-4)=4u+4v+uv.")
    # In (5.4) on this edge, 8 <= r < 40 gives 4 <= Q < 20/3.
    # Check the strict margin for L > 2T in B.6, even at Q=4.
    assert edge.subs(r, 8) == 4 and edge.subs(r, 40) == sp.Rational(20, 3)
    assert sp.cancel(sp.diff(edge, r) - 64 / (r+8)**2) == 0
    exponent = F(4**3, 3) - F(5, 2)
    exp_lower = sum(exponent**k / factorial(k) for k in range(9))
    assert exp_lower > 8 * F(23, 3)**2 * (40 + 8 * 41)
    print("B.6: Taylor sum through degree 8 at 113/6 exceeds 8(23/3)^2*368.")

    # Apply the upper-direction bounds of B.6 on 8 <= r < 40.
    # n=1+r, c=8n, T=r+c, d=L-T>T. Hence 9<=n<41 and d>80.
    assert 5 * F(5*8, 45) > F(13, 10) + F(9*41, 10**6)  # 5 U_- > U_+
    assert (14 - F(3, 4))/6 - F(3, 2*80) > 2
    # exp(26 n^3) > (26 n^3)^9 / 9! bounds the terms involving Y(T).
    assert F(10**12 * factorial(9), 26**9 * 9**13) < F(1, 100)
    assert -2*F(95, 100) + F(32, 5*(8*9)**5) + F(1, 100) < 0
    print("B.6: upper-direction margins remain strict at Q=4, n>=9, d>80.")


def examples():
    # Membership tests only. No hypothesis D=0 is imposed on these triples.
    for H, r, b, expected in [
        (12, 4, 4, "left"), (14, 6, 4, "right"),
        (16, 8, 3, "excluded"), (16, 8, 4, "excluded"),
        (17, 9, 4, "excluded"), (15, 8, 4, "right"),
        (17, 8, 4, "excluded"), (15, 6, 4, "left"),
        (18, 6, 4, "excluded"),
    ]:
        assert 3**5 < H**3 < 48**3 and 9*b >= H
        assert (b + F(H, 2))**5 >= 2**9 * H**2
        z = F(2*(b+r), 2*b+H)
        assert F(1, 2) < z < 2 and 0 <= r <= H
        Q = F(r*(H-r), H)
        if Q >= 4:
            which = "excluded"
        elif r <= 4 or (4 < r <= 8 and H-r > 8):
            which = "left"
        else:
            assert r > 4 and -8 <= r-H <= 4
            which = "right"
        assert which == expected
        print(f"H={H} r={r} b={b} lambda={r-H} q={Q} z={z} upper: {which}")


def leaves(line, roots):
    """Read one line of the prefix forest, preserving both closed halves."""
    tokens = iter(line)

    def visit(box):
        token = next(tokens)
        if token in "012345678":
            yield box
            return
        assert token in "xh"
        j = 0 if token == "x" else 2
        left, right = list(box), list(box)
        left[j+1] = right[j] = (box[j] + box[j+1]) / 2
        yield from visit(left)
        yield from visit(right)

    for root in roots:
        yield from visit(root)
    assert next(tokens, None) is None


def cover(pieces, start, stop):
    cursor = start
    for a, b in sorted(pieces):
        assert a == cursor < b
        cursor = b
    assert cursor == stop


def sections():
    # At r=4 every selected leaf starts below 4 and contains a point
    # with q(4)=4-16/H<4, so neither clause in left.cpp::skip can hold.
    rows = (HERE / "left.tree").read_text().splitlines()
    assert len(rows) == 9
    for cut, row in zip((0, 8), rows[-2:]):
        roots = bands((F(9, 4), 8), HEIGHT)
        spans = [(a, b) for x, y, a, b in leaves(row, roots) if x < 4 <= y]
        cover(spans, *HEIGHT)
        print(f"Left c={cut}: {len(spans)} closed leaves reach r=4 from below over H in [99/16,48].")

    # At lambda=-8, 4<r<8 corresponds to 12<H<16. On this open segment
    # r+b/2-H/4=(3*r-8)/4+b/2>0 for every b>0. Thus positive.cpp::skip
    # cannot discard any box containing an eligible point.
    first = (HERE / "positive.tree").read_text().splitlines()[0]
    boxes = list(leaves(first, bands((-8, F(-15, 2)), HEIGHT)))
    spans = [(a, b) for x, y, a, b in boxes if x == -8]
    cover(spans, *HEIGHT)
    required = [(max(a, 12), min(b, 16)) for a, b in spans if a < 16 and b > 12]
    cover(required, 12, 16)
    print(f"Right lambda=-8: {len(spans)} closed leaves, {len(required)} meeting 12<H<16.")
    for a, b in spans:
        if a < 16 and b > 12:
            print(f"  Enclosing H interval [{a},{b}]. Box coverage does not change (8.2).")


if __name__ == "__main__":
    predicates()
    examples()
    sections()
