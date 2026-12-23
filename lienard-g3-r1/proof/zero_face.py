"""Separate checks for the zero-strength faces. Use --replay to rerun
the unmodified sextic solver on every closed leaf meeting rho=0.
"""
import argparse
from collections import Counter
from fractions import Fraction as Q
import gzip
import os
from pathlib import Path
import subprocess
import tempfile
import sympy as S

if not __debug__:
    raise RuntimeError("Python assertions required")
ROOT = Path(__file__).resolve().parents[1]
COMP = ROOT / "prior/sextic-round"


def algebra():
    # Recover both common zeros and decide strict signs with rational arithmetic.
    a, z, u = S.symbols("alpha z rho")
    w = (a**2/24 - a*z/6 + (S.Rational(21,160) + 5*a/64)*z**2
         - 9*z**3/80 + S.Rational(165,7168)*z**4)
    wz = w.diff(z)
    res = S.factor(S.resultant(w, wz, z))
    poly = S.Poly(res/a**2, a).monic()
    assert poly.degree() == 4 and poly.count_roots(-S.oo, S.oo) == 2
    line = S.Poly(S.subresultants(w, wz, z)[-2], z)
    assert line.degree() == 1
    lead, constant = line.all_coeffs()
    z0 = -constant/lead

    def at_root(expr):
        num, den = S.fraction(S.cancel(expr.subs(z,z0)))
        return (S.Poly(num, a, domain="QQ").rem(poly),
                S.Poly(den, a, domain="QQ").rem(poly))

    for expr in (w, wz):
        num, den = at_root(expr)
        assert num.is_zero and den.gcd(poly).degree()==0
    for left, low, high, sign in [(767747,134,135,-1), (1419122,97,98,1)]:
        l, r = S.Rational(left,10**6), S.Rational(left+1,10**6)
        assert poly.count_roots(l,r)==1
        assert S.Poly(lead,a).count_roots(l,r)==0
        def prove_sign(expr, target):
            num, den = at_root(expr)
            assert num.count_roots(l,r)==den.count_roots(l,r)==0
            assert target*num.eval(l)*den.eval(l)>0
        prove_sign(z-S.Rational(low,100),1)
        prove_sign(z-S.Rational(high,100),-1)
        prove_sign(w.diff(a),sign)
        prove_sign(wz.diff(z),sign)
        print(f"alpha in ({left},{left+1})/10^6, z in ({low},{high})/100,"
              f" signs of W_alpha and W_zz both {sign:+d}")
    phi = S.Function("Phi")(u,a,z)
    norm = u**2*z
    dot = lambda expr: z*S.diff(expr,z)
    j = norm*phi
    for lhs, rhs in [(dot(j),phi+dot(phi)),(dot(dot(j)),phi+3*dot(phi)+z**2*phi.diff(z,2)),
                     (j.diff(a),phi.diff(a))]:
        assert S.simplify(lhs-norm*rhs)==0
    assert w.subs({a:S.Rational(11,10),z:1}) == -S.Rational(2801,537600)
    print("Euler derivatives, shape derivative and Section 12 value checked.")


def quartic():
    count = Counter()
    for row in gzip.open(ROOT / "verify/checks/main-boxes.txt.gz","rt"):
        side, c, end, b, top, steps, rule, v0, v1, d0, d1 = row.split()
        c, end, b, top, v0, v1, d0, d1 = map(lambda s: Q(float.fromhex(s)),
                                             (c,end,b,top,v0,v1,d0,d1))
        if c != 0:
            continue
        assert 0 < end <= Q(1,2)
        assert rule in ("I","D")
        if rule=="I":
            assert v0>0 or v1<0
        else:
            assert (d0>0 if side=="1" else d1<0)
        if b<=Q(3,4)<=top:
            assert v1<0
        count[side,rule]+=1
    assert count=={("1","I"):5,("1","D"):6,("2","I"):37,("2","D"):26}
    print("Archived quartic leaves at C=0, (side, rule)", sorted(count.items()))


def sextic(replay):
    face = []
    events = Counter()
    counts = Counter()
    for row in gzip.open(COMP/"checks/core.gz","rb"):
        r0,r1,a0,a1,z0,z1,k,tag = row.decode("ascii").split()
        if float.fromhex(r0)!=0:
            continue
        face.append(row)
        counts[int(tag)]+=1
        a,b,c,d=map(lambda v: Q(float.fromhex(v)),(a0,a1,z0,z1))
        assert float.fromhex(r1)>0 and Q(21,64)<=a<b<=Q(29,16) and Q(1,32)<=c<d<=4
        # Distributional mixed derivative of the rectangular indicator.
        for x,y,value in [(a,c,1),(b,c,-1),(a,d,-1),(b,d,1)]:
            events[x,y]+=value
    assert {k:v for k,v in events.items() if v}=={
        (Q(21,64),Q(1,32)):1,(Q(21,64),4):-1,
        (Q(29,16),Q(1,32)):-1,(Q(29,16),4):1}
    assert len(face)==11973 and counts=={1:5272,2:4421,3:188,4:2092}
    print("Exact sextic face cover [21/64,29/16] x [1/32,4],"
          " archived tags",sorted(counts.items()),flush=True)
    if not replay:
        return
    tmp=ROOT/"work/tmp"
    tmp.mkdir(exist_ok=True,parents=True)
    with tempfile.TemporaryDirectory(dir=tmp) as out:
        for mode in ("STANDARD","DIRECTED"):
            exe = Path(out)/"recheck"
            subprocess.run([os.environ.get("CXX","g++"),"-std=c++20","-O3",
                            "-fno-fast-math","-frounding-math","-ffp-contract=off",
                            "-D"+mode,str(COMP/"src/core_replay.cpp"),"-o",str(exe)],
                           check=True,env={**os.environ,"TMPDIR":out})
            msg = subprocess.check_output([str(exe)], input=b"".join(face)).decode().strip()
            assert msg=="Verified 11973 boxes, V 5272 J 4421 F 188 G 2092.",msg
            print(mode,msg,flush=True)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--replay",action="store_true")
    args=parser.parse_args()
    algebra()
    quartic()
    sextic(args.replay)
