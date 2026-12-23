"""Exact rational side checks. Requires Python 3 and SymPy."""
from math import comb, factorial
from sympy import Poly, Rational as Q, symbols

if not __debug__:
    raise SystemExit('Run with assertions on.')

r = symbols('r')
b0 = Q(87,25)
assert b0**5 < 512
p = Poly(b0*(1+r)*(b0**2*((r-Q(1,2))**2/3+Q(1,4))-Q(9,4))**2-3,r)
assert p.eval(-Q(1,2)) > 0 and p.count_roots(-Q(1,2),None)==0
k = Q(11,12)**2 - Q(9,11)**2
assert Q(512,48)*k*k > Q(5,19)   # sqrt(24)>24/5
print('C1 and final segment inequalities passed')

a = Q(40,121)
P = Poly(a**2/24-a*r/6+(Q(21,160)+5*a/64)*r**2-9*r**3/80+165*r**4/7168,r)
J = Poly(a-8*r/5+24*r**2/35,r)
for j,sgn in zip([120,348,1796,2621],[1,-1,-1,1]):
    lo,hi = Q(j,1000), Q(j+1,1000)
    assert P.eval(lo)*P.eval(hi)<0 and J.count_roots(lo,hi)==0 and sgn*J.eval(lo)>0
    print('weak root in',lo,hi,'type',sgn)

# exp(z) > sum_{j=0}^n z^j/j!, z positive.
def lower_exp(z, degree=80):
    return sum(Q(z)**j/factorial(j) for j in range(degree+1))

assert lower_exp(15)>1000*Q(57,4)**2
assert lower_exp(Q(27,4)**2-1)>1000*22**2*678**2
assert Q(1,4)*(4*Q(9,8)**2+1)**2 * 100 < lower_exp(7)
assert 4000*188**2*208**4 < lower_exp(99)
print('outer wings passed')

# Integrate the polynomial majorant in (G13) exactly.
val=22*Q(71,100)
Ptail=Q(22)
for j in range(4):
    Ptail += Q(2*comb(3,j),(j+2)*512**j) * Q(171,100)**(3-j)*r**(j+2)
Ptail=Poly(Ptail.subs(r,r+1),r)
for scale,wt in [(2,1),(4,Q(1,1000))]:
    val += Q(71,100)*wt*sum(
        coeff*factorial(j)*scale**(j+1) for ((j,),coeff) in Ptail.terms())
assert val<150
print('G13 upper bound',val,'< 150')
for u in [Q(11,100),Q(51,100)]:
    assert 16*u**5*(1-u)**12 > Q(27,100)**8
assert lower_exp(Q(7,10))>2
assert (Q(25,4)+8*8*Q(7,10))/256<Q(1,5)
assert Q(1002,1000)+2*(215+40*5*Q(7,10))/512+Q(20,256)<Q(27,100)*16
assert Q(17,22)<(1-Q(111,1000))**2
assert Q(1,2)>(1-Q(309,1000))**2
assert lower_exp(Q(64,3)-Q(5,2))>4*11**2*18*11
assert lower_exp(Q(1000,44))>72*11**3
assert lower_exp(8*8)>1000*10**7*8**8
assert lower_exp(19)>10**8
assert 8*8**4*(9+Q(1,5)) < Q(1,100)*lower_exp(19)
print('G and H rational margins passed')


# Shape normalization and rational margins for J1, M3, L, N, P.
def shape(w):
    return 1 - 1/(1+2*w)**2
assert shape(Q(1,9)) == Q(40,121)
assert shape(Q(2,9)) == Q(88,169)
assert shape(Q(1,3)) == Q(16,25)
assert Q(1,4)-Q(1,6)>Q(1,13)
assert Q(43,2048)>Q(1,48)
assert Q(21,2)*(1-Q(21,2*48))>8 and Q(9,2)*(1-Q(9,2*48))>4
assert Q(9)*(1-Q(9,128))>8 and Q(17,4)*(1-Q(17,4*128))>4
assert (Q(28,43))**3>Q(51,100)**2 and Q(56,59)**3>Q(9,10)**2
assert (Q(32,3)**2*(Q(1,2)+Q(2,27))-Q(21,2)**2/2)**2 > 3*(Q(32,3)+Q(21,2))
assert 48**4>192*50*(9*61-1)
assert 16*Q(1,400)**5*Q(3,5)**12>Q(15,1000)**8
assert Q(81,100)*92*16/12**3<Q(7,10)
assert Q(3,100)*Q(84,100)*12*7>2
assert lower_exp(4)>54 and lower_exp(8)>2900
assert Q(53,54)**3/Q(7,2)>(Q(47,100)+Q(1,32))**2
assert lower_exp(6)>400 and 400**36>10**35*12**24
assert Q(13,10)**2>Q(3,2)
print('Shape and right wing rational margins passed')
# (G14) gives a lower bound throughout [.1,.4] by endpoint comparison.
for u in [Q(1,10), Q(2,5)]:
    assert 16*u**5*(1-u)**12 > Q(18,100)**8
assert Q(70711,100000)**2>Q(1,2)
for e,c in [(Q(1,100),Q(18,100)), (Q(24,1000),Q(17,100))]:
    assert (2*(1-Q(70711,100000)))**2*(1-e-Q(70711,100000))*(Q(9,10)-e)**3/2>c**2
assert Q(34,100)**2*Q(124,3)>Q(213,100)**2
assert Q(36,100)**2*Q(7*128,9)*Q(98,100)**4>Q(301,100)**2
assert (32+Q(128,3)+Q(1,10**8))/(2*Q(7*128,9)*Q(98,100))<Q(2,5)
assert (32+Q(1,10**8))/(2*Q(124,3))<Q(2,5)
assert Q(100,3*12**3)<Q(2,100)
assert Q(128,5*12**5)+Q(8192,5*32**5)<Q(16,10**5)
for size, g, z, gap, slack in [
        (128,Q(16,10**5),2,Q(3,4),Q(1,256)),
        (48,Q(66,10**4),Q(9,4),Q(11,8),Q(1,16))]:
    assert 6*(g+Q(32,5*size**2))+Q(1,10**8)<slack
    assert -gap+Q(1,1024)+Q(3,2)*z**2*(2*g**2+Q(16,3*size))<-Q(1,4)
assert Q(7*128**3,12288)>201*5 and lower_exp(5)>128
assert Q(2000)*Q(3,4)>30*Q(231,100)+200+140*Q(72,10)
assert lower_exp(Q(231,100))>10 and lower_exp(Q(72,10))>1260 and 1260**3>2000*10**6
print('Entrance and Schwarzian rational margins passed')


# Phase boundaries and terminal density estimates in Theorem Q.
u0=Q(49,3*12**3)
v0=Q(256,3*48**3)
assert u0+v0<Q(11,1000)
assert 213*u0+425*v0<Q(5,2)
assert 15*213*u0+33*425*v0<42
assert Q(213,100)**2>Q(9,2) and Q(425,100)**2>18
assert Q(1,4)+Q(13,48**2)<Q(26,100)
pmax=Q(1,2)+Q(13,48**2)
assert pmax*(1+pmax)<Q(77,100)
assert (Q(22,7)/16)**2*5<Q(45,100)**2
assert (Q(11,12)*Q(6,5)*Q(45,100)*Q(5,16)*48**2)**2>Q(5,2)**2*Q(77,100)*Q(74,10)**5
assert 24*10**6*128**7*1000<2**96
assert Q(9,2)*Q(27,16)<8
print('Q: terminal density, velocity and derivative margins passed')

