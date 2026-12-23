"""Rational checks of weak limits and inequalities used in the proofs."""
from sympy import symbols, Rational as Q, Poly, diff, expand, factor, binomial
from sympy import discriminant, oo, sign, factorial, sqrt

if not __debug__:
    raise RuntimeError("Run Python with assertions enabled.")

A,B,z,a = symbols('A B z a')
co = [A,B,1]
W = expand(diff(sum(z**(i+j+1)*co[i]*co[j]*binomial(2*(i+j+2),i+j+2)
               / (4**(i+j+2)*(2*i+3)*(2*j+3)) for i in range(3)
               for j in range(3)),z))
assert expand(W-(A*A/24+A*B*z/12+(21*B**2/640+5*A/64)*z**2
                 +9*B*z**3/160+Q(165,7168)*z**4))==0
print('W =',W)
sample1 = W.subs({A:0,B:-1,z:Q(16,13)})
sample2 = [W.subs({A:Q(1,10),B:-Q(11,10),z:t})
           for t in (Q(8,65),Q(1,2),Q(16,13))]
print("Separators",sample1,sample2)
assert sample1 < 0 and list(map(sign,sample2))==[-1,1,-1]
P = W.subs({A:a,B:-2})
H = factor(discriminant(P,z))
print('Discriminant =',H)
D = Poly(2178515625*a**4-8334725000*a**3+11654725320*a**2
         -7110966240*a+1604597904,a)
assert expand(H*27622008422400000 - a**2*D.as_expr())==0
assert D.count_roots(-oo,oo)==2 and D.gcd(D.diff()).degree()==0
for i in (767747,1419122):
    assert D.count_roots(Q(i,10**6), Q(i+1,10**6))==1
for c,n in [(Q(21,64),4),(Q(7,8),2),(Q(29,16),0)]:
    R = Poly(P.subs(a,c),z)
    assert R.count_roots(0,oo)==n and R.gcd(R.diff()).degree()==0
    print("shape",c,"simple positive roots",n)
# Strong-end estimates; decimals in proofs are fixed rational constants.
s,h = symbols('s h')
t = Q(3,8)+s/2
L = s*t-(1+h*s)*t**2/2+h*t**3/3
for c in [-Q(5,32),Q(5,4)]:
    R=Poly(L.subs(h,c),s)
    assert R.eval(Q(3,16))<0 and R.diff().eval(0)>0
    assert R.diff().count_roots(0,Q(3,16))==0
assert 1-Q(5,4)*Q(3,16)-Q(5,6)*Q(13,16)>0
for tau,lo,hi,der in [(Q(1,16),Q(3,100),Q(8,100),Q(12,100)),
                     (Q(1,32),Q(14,1000),Q(5,100),Q(8,100))]:
    c = 1-tau
    err = Q(1,10**12)
    assert 1-sqrt(c)-err>lo
    assert (tau+2*sqrt(2*tau)/96)/(2*c*Q(3,5))+err < hi
    assert sqrt(2)*lo**Q(5,8)*(1-hi)**Q(3,2)/c > der
    assert der*Q(3,5)*96 > 1/(2*c**Q(3,2))+err
# e^(1/8) < 8/7.
assert Q(8,7)/(8**10*factorial(10)) < Q(4,10**16)
from sympy import subresultants
L = subresultants(P,P.diff(z),z)[-2]
for i,clo,chi in [(767747,134,135),(1419122,97,98)]:
    lo,hi = Q(i,10**6),Q(i+1,10**6)
    for f in [L.diff(z),L.subs(z,Q(clo,100)),L.subs(z,Q(chi,100))]:
        assert Poly(f,a).count_roots(lo,hi)==0
    assert L.subs({a:lo,z:Q(clo,100)})*L.subs({a:lo,z:Q(chi,100)})<0
    print("Double zero bracket",Q(clo,100),Q(chi,100))
print("All exact checks passed.")
# Uniform positive-profile comparison at rho >= 4096.
delta=Q(17,64)
assert 144/(5*512**2*delta**5) < Q(1,10)
assert Q(9,10)/sqrt(2*delta)>1
assert Q(10,9)*(sqrt(delta)*(1+sqrt(delta/(1-delta)))+sqrt(2)-1/sqrt(1-delta))<Q(6,5)
assert sqrt(2)*(1-Q(96,512)**2)>Q(136,100)
t0=Q(49,100)
assert (512*t0**3/12-sqrt(Q(2,100)))**2/t0>45
assert 32*512*8 / 2**45 < Q(1,100)
print("Positive profile constants passed.")
d=Q(16,5)
mm=Q(17,64)
assert d/512**Q(2,5) < mm
rr = sqrt(d/2)/64
assert rr< Q(1,50) and 3*rr<Q(6,100)
assert 12/(64*d**2)<Q(2,100)
assert 144/(5*d**5*Q(98,100)**2)<Q(9,100)
assert Q(20,17)*(sqrt(mm)*(1+sqrt(mm/(1-mm)))+sqrt(2)-1/sqrt(1-mm)
                 +sqrt(2*d)/64*(sqrt(2)-1)) < Q(13,10)
assert sqrt(2)*(1-(96/(512*Q(98,100)))**2)>Q(135,100)
assert (512*t0**3/12-sqrt(Q(2,100))-512**Q(1,5)/128)**2/t0>44
assert 32*512*8/2**44< Q(1,100)
assert (sqrt(2)/32)**Q(4,5)/64 < Q(3,2048)
assert (sqrt(2)/64)**Q(4,5)/64 < Q(1,1024)
print("Coalescing root estimates passed.")

# Independent low-order check of (P8). Use ordinary powers of r, not r^2.
# Let L be the first-degree subresultant from the weak-limit computation.
from sympy import cancel, fraction
r=symbols('r')
def invert_euler(v,offset):
    R=Poly(v,r)
    if offset==0:
        assert R.eval(0)==0
    return expand(sum((coeff*r**k)/(k+offset) for (k,),coeff in R.terms() if k+offset))
p=a-1+(z*(1-r**2)-1)**2
f=[1]
phi=[0]
g=[1]
h=[0]
moments={}
for n in range(1,5):
    phi.append(invert_euler(2*r*p*f[n-1],2))
    f.append(expand((phi[n]-sum(f[i]*f[n-i] for i in range(1,n)))/2))
    h.append(expand(sum(phi[i]*(g[n-i]-h[n-i]) for i in range(1,n+1))))
    g.append(invert_euler(h[n],0))
    if n%2==0:
        terms = Poly(h[n],r).terms()
        assert all(k%2==0 for (k,),v in terms if v!=0)
        moments[n]=expand(sum(v*binomial(k,k//2)/(2**k) for (k,),v in terms))
assert expand(moments[2]-2*P)==0
# Evaluate beta=-z D_4/(2 W_a) at each common zero, exactly.
z0=cancel(-L.subs(z,0)/L.diff(z))
num,den=fraction(cancel((-z*moments[4]/(2*P.diff(a))).subs(z,z0)))
num=Poly(num,a,domain="QQ").rem(D)
den=Poly(den,a,domain="QQ").rem(D)
bounds=[(Q(-531,10**9), Q(-530,10**9)), (Q(-10565,10**6), Q(-10564,10**6))]
roots=D.intervals(eps=Q(1,10**20))
assert len(roots)==2
for ((low,high),multi),(b0,b1) in zip(roots,bounds):
    assert multi==1 and low<high
    for poly in (den,num-den*b0,num-den*b1):
        assert poly.eval(low)!=0 and poly.eval(high)!=0 and poly.count_roots(low,high)==0
    assert b0 < num.eval(low)/den.eval(low) < b1
    print('Rigorous bounds for the quadratic coefficient:',b0,b1)
