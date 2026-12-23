"""Exact auxiliary checks. These do not replace the analytic estimates."""
from fractions import Fraction as Q
from math import comb, factorial
import sympy as sp


def lower_exp(x, n):
    return sum(x**j / factorial(j) for j in range(n+1))


def check_constants():
    # Q6: exponential tail at L=192. Subsequent log derivative is negative.
    L = Q(192)
    assert 10**9 * L**19 < lower_exp(L**3 / 768, 30)
    assert 19 < 3*L**3/768
    # Q7 and the two pieces of Q8.
    assert Q(8,9)*(1-Q(81,113)) > Q(24,100)
    assert (Q(142,100)*Q(78,10)/L+36000/L**3)/Q(43,100) < Q(15,100)
    assert (Q(142,100)*Q(46,10)/L+36000/L**3)/Q(7,10) < Q(15,100)
    assert Q(55,10)/L + Q(15,100) + 2/L**5/Q(43,100) < Q(24,100)
    # Q10: the error bound at L=24. Monotone after this point.
    L, s, T, c = map(Q, [24, 6, 3, 21])
    err = Q(1,10**9)
    assert 1000 * L**9 / err < lower_exp(7 * L**3 / 1536, 100)
    assert 9 < 21*L**3/1536
    # Q11 and Q13. Use strict rational bounds on sqrt(21) and sqrt(24).
    a, b, B = Q(458,100), Q(489,100), Q(49,10)
    assert a*a < c and b*b < L < B*B
    assert (s*T + B)*B/(2*c*a*s) < Q(1,10)
    assert lower_exp(Q(13,4),20) > 25
    assert 2*Q(4,100)*Q(85,100)**3 / (1+Q(13,16)) > Q(16,100)**2
    N = s/(10*b)
    positive = Q(16,100)/c * (5*s/6)**2
    negative = (N+err)/(3*s*T/4)**2 + err + Q(11,10)*s/(2*c*a) + 4*N/s
    assert positive*L/s**2 > Q(126,1000)
    assert negative*L/s**2 < Q(84,1000)
    assert 2*24**3 < 192**2 and 2*192**3 < 4096**2
    # Taylor remainder. exp(1/8) <= 8/7 by the geometric series.
    assert Q(8,7)*Q(1,8)**10/factorial(10) < Q(4,10**16)
    print("Q6-Q13, rectangle overlap and Taylor constants checked with rationals.")


def check_weak():
    C, r = sp.symbols("C r")
    up, um, vp, vm, np, nm, Gp, Gm, p, q = sp.symbols("up um vp vm np nm Gp Gm p q")
    E, E1 = (up-um)/(2*C*r), (vp-vm)/(2*C*r)
    residue, derivative = -4*r**2*E, -4*r**2*E1
    ode_e, ode_e1 = 3*E, 3*E1
    for s, u, v, n, G in [(1,up,vp,np,Gp),(-1,um,vm,nm,Gm)]:
        f, g = 1+s*C*r*u, 1+s*C*G
        H = 1-1/f**2
        dH = 2*s*C*r*v/f**3
        dm, dn = u*(1/f+1/f**2), 2*v/f**3
        residue += H*g/C**2 + r**2*u**2*(2/f+1/f**2) - r*dm*G
        derivative += g*(dH+H*s*C*n)/C**2
        derivative += 2*r**2*u*v*(1/f+1/f**2+1/f**3)-r*(dn*G+dm*g*n)
        ode_e += s*(p-(2+1/f)*u)/(2*C*r) - u**2/(2*f)
        ode_e1 += s*(q-(2+1/f**2)*v)/(2*C*r) - v*dm/2
    for expr in (residue, derivative, ode_e, ode_e1):
        assert sp.cancel(expr) == 0
    print("Both divided-difference equations and both cancellations in Q17 verified.")


def check_positive_profile():
    v = sp.Symbol("v")
    shape = [Q(11,30), Q(-2,5), Q(1,7)]
    total = 0
    for i,a in enumerate(shape):
        for j,b in enumerate(shape):
            k = i+j+2
            total += (k-1)*a*b*Q(comb(2*k,k),4**k)*v**(k-2)
    W = sp.Poly(sp.expand(537600*total), v)
    assert W.all_coeffs() == [12375,-60480,116760,-98560,27104]
    assert W(0) > 0 > W(1) and W(2) > 0
    assert sp.discriminant(W.diff().diff()) < 0
    print("Positive quadratic profile: the weak polynomial is strictly convex with two roots.")


def check_airy_comparison():
    x = Q(11,5)
    f = 1-x**3/6+x**6/180-x**9/12960
    g = x-x**4/12+x**7/504-x**10/45360
    assert g > 0 and f+g/2 > 0
    # Verify (1 + 3*pi/(2*x**1.5))**(2/3) < 1.82 by rational upper estimates.
    assert Q(326,100)**2 < x**3
    assert (1+3*Q(22,7)/(2*Q(326,100)))**2 < Q(182,100)**3
    assert (2-Q(59,100))**2 < 2
    print("I11: rational bounds for the ordered Airy thresholds passed.")


def check_limits():
    def moment(j):
        return Q(comb(2*j,j), 4**j)
    coeff = [moment(2)/9, -4*moment(3)/15, 3*moment(4)/25]
    assert [80*x/coeff[0] for x in coeff] == [80,-160,63]
    x = sp.Symbol("x")
    assert sp.integrate((1-x**2)**2, (x,-1,1)) == sp.Rational(16,15)
    print("S12 linear profile derivative has coefficients 80, -160, 63.")
    print("Damping integral across the shrinking positive interval is 16/15.")


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Assertions must be enabled.")
    check_constants()
    check_weak()
    check_limits()
    check_positive_profile()
    check_airy_comparison()
