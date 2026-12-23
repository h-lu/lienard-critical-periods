"""Independent symbolic checks of formulas used in the manuscript.

Tests identities with free indeterminates. This file does not replace the
analytic inequalities, initial-value arguments or the interval checkers.
"""
from sympy import (symbols, Integer as Z, Rational as Q, diff, factorial, binomial,
                   expand, factor, cancel, integrate, solve)

if not __debug__:
    raise RuntimeError("Assertions must be enabled")
done = 0


def check(name, expression):
    global done
    remainder = cancel(expression)
    if remainder != 0:
        raise ArithmeticError(f"{name}: {factor(remainder)}")
    done += 1
    print(f"{done:2d}  {name}")


def D(mapping, expression):
    return sum(d * diff(expression, x) for x, d in mapping.items())


def geometry():
    a, f, k, m, g, l = symbols("a f k m g l")
    q = (a-f)**2/(4*a*f)
    check("gap identity for reciprocal squares",
          (a+f)**2/8 * (1/a**2+1/f**2) - (1+q)*(1+2*q))
    # Transfer of -9M/8 through the weighted averaging lemma.
    check("gap sum of squares before the second reversal",
          (3*k+2*k**2-m)/(1+m) -
          (3*k-Q(9, 8)*m + (m/8+2*(k-3*m/4)**2)/(1+m)))
    check("logarithmic convexity bound",
          g**2/2+(2*g-l)*(l-g) - (l**2/2-3*(l-g)**2/2))
    s, p, dp, j, y, z, zy, zyy = symbols("s p p1 j y z zy zyy")
    d = {s: 1, p: dp, j: 1/j-p, z: -z/j**2, g: 2*z/j**3,
         zy: -zy/j**2+2*z**2/j**3,
         zyy: -zyy/j**2+6*z*zy/j**3-6*z**3/j**4}
    check("variation of the length",
          D(d, s/j**2-y*g/2) - (j-2*s*d[j]-y*z)/j**3)
    check("radial comparison",
          D(d, (j-2*s*d[j])/z) - (p+2*s*dp)/z)
    E = 3*z*zy+j*zyy
    check("opposing force and third entrance derivative", D(d, E) + p*zyy)
    check("source of the curvature estimate",
          D(d, E)+p*E/j-3*p*z*zy/j)
    H, r, t = symbols("H r t")
    average = integrate((r-s)**2/H-(r-s),(s,0,t))/t
    check("average on the right exterior",
          average - (t-3*r/2+3*H/4)**2/(3*H) - r*(r-H)/(4*H) + 3*H/16)


def contact():
    x, y, z, zp, zpp, R, u, v, C, S = symbols("x y z zp zpp R u v C S")
    d = {y: z, z: zp, zp: zpp, R: z*u, u: z*v}
    B = zp/z

    def schw(f):
        return D(d, D(d, f))/f - 3*(D(d, f)/f)**2/2

    def linear(f):
        return D(d, D(d, f))-3*C*D(d, f)+(3*C**2/2-S)*f

    check("Schwarzian composition",
          schw(z*R)-schw(z)-z**2*(v/R-3*(u/R)**2/2))
    check("centered second derivative",
          linear(z*R)-z*((schw(z)+3*(B-C)**2/2-S)*R+3*(B-C)*z*u+z**2*v))
    check("cancellation on the distant lower tail",
          linear(z*R).subs(C,B)-z*((schw(z)-S)*R+z**2*v))
    check("free centering at the lower contact",
          linear(z)*z-3*(zp-C*z)**2/2 - z**2*(schw(z)-S))
    j = symbols("j")
    d[j] = z
    h = z/j**2
    check("second derivative of the removed terminal density",
          D(d,D(d,h))-h*(zpp/z-6*B*z/j+6*(z/j)**2))
    b, db = symbols("b db")
    t_der = {z: -z/j**2, b: 2*z/j**3, db:2*z*(b-3*z/j)/j**3}
    check("Schwarzian change between successive fixed sections",
          D(t_der,db-b**2/2)+6*z**2/j**4)


def transition():
    # Moving initial ordinate. Differentiation along it is d_x + P d_Y.
    p, dp, h, W, M, N, K, e, e2, e3 = symbols("p dp h W M N K e e2 e3")
    dy = {p: dp*W, dp: 2*h*W, W: p*W-1, M:p*M,
          N:dp*M**2+p*N, K:2*h*M**3+3*dp*M*N+p*K}
    check("logarithmic derivative of a scalar transition",D(dy,N/M)-dp*M)
    SM = K/M-3*(N/M)**2/2
    check("Schwarzian source of the cubic field", D(dy,SM)-2*h*M**2)
    N0 = -p**2
    K0 = D({p:dp},N0) - p*dy[N].subs({M:1,N:N0})
    check("initial third derivative on the moving tip", K0 - p**4+3*p*dp)
    # v(e(x), x) = constant. e' = e, e'' = e2, e''' = e3.
    e_second = solve(N+2*dy[M]*e+dy[W]*e**2+W*e2,e2)[0]
    e_third = solve(K+3*dy[N]*e+3*D(dy,dy[M])*e**2+D(dy,dy[W])*e**3
                    +3*(dy[M]+dy[W]*e)*e2 + W*e3, e3)[0].subs(e2,e_second)
    check("implicit logarithmic derivative",
          (e_second/e-N/M-(p+1/W)*e).subs(M,-W*e))
    check("implicit Schwarzian",
          (e_third/e-3*(e_second/e)**2/2 - SM -
           (p**2/2+p/W+3/(2*W**2)-W*dp)*e**2).subs(M,-W*e))
    j, z, mx, mxx, v, w = symbols("j z mx mxx v w")
    dr = {mx:mxx,j:z}
    dt = {mx:2*v/j**3}
    # At fixed position, both explicit parameter and t vary.
    check("fixed-position second logarithmic derivative",
          D(dr,mx-1/j**2)+dt[mx]-mxx-2*(v+z)/j**3)
    q, k, F, V, H = symbols("q k F V H")
    fixed = {F:k*q*V, V:H, p:dp, dp:2*h}
    VF = (1/F-F+k*q*p)
    dV = D(fixed,VF)/(k*q)-V
    check("scaled first field", dV - (dp-(2+1/F**2)*V))
    check("scaled second field", D(fixed,dV) - (2*h+2*k*q*V**2/F**3-(2+1/F**2)*H))
    check("derivative of log-variation field",
          D(fixed,D(fixed,(1-1/F**2)/q)) - (2*k*H/F**3-6*k**2*q*V**2/F**4))
    wt, L, A, B = symbols("wt L A B")
    # wt' = -3 L wt/2 and L' = -L^2 for L=1/(d+T0-t).
    fixed = {wt:-3*L*wt/2,L:-L**2,z:A*z,A:B}
    check("second weighted density before the moving cut",
          D(fixed,D(fixed,wt*z))/(wt*z) - (A**2+B-3*L*A+15*L**2/4))


def weak():
    z, x, a, b = symbols("z x a b")
    j = a*x/3+b*x**3/10+x**5/28
    # First variation of the clock is of order kappa^2.
    period = sum(expand(j**2).coeff(x,2*i)*(2*z)**i*binomial(2*i+2,i+1)/4**(i+1)
                 for i in range(1,6))
    W = a**2/24+a*b*z/12+(21*b**2/640+5*a/64)*z**2+9*b*z**3/160+165*z**4/7168
    check("weak period polynomial from the angular equation",diff(period,z)/2-W)
    check("value for the example testing the profile quantifier",
          W.subs({a:Q(11,10), b:-2, z:1}) + Q(2801,537600))
    t, u, s = symbols("t u s", positive=True)
    q = integrate(s**Q(1,2)*((z-s)**2-2*(z-s)+a),(s,0,t))/t**2
    ratio = integrate(q,(t,0,z)).subs(z,u**2)
    check("leading branch comparison at the low fold",
          ratio-(4*u/3)*(a-8*u**2/5+24*u**4/35))


def separating_intervals():
    d, e, L, t, x, u = symbols("d e L t x u")
    p = (L*(1-t)-d)*(L*(1-t)-e)
    v, w = 1-d/L, 1-e/L
    h, k = L/(d+e-2*L), L/(2*L-d-e)
    check("first root in row U", -p-L*(e-L)*(v-t)*(1+L*t/(e-L)))
    check("first root in row L", -p-L*(d+e-2*L)*(v+h*v**2-t-h*t**2))
    check("second root in row D", p-L*(L-d)*(w-t)*(1-L*t/(L-d)))
    check("second root in row R", p-L*(2*L-d-e)*(w-k*w**2-t+k*t**2))
    check("first separating interval endpoint",
          (1-4*(v+h*v**2))*L*(d+e-2*L) - (2*L**2-3*(d+e)*L+4*d*e))
    check("sextic attaining example",
          integrate((u-1)*(u-10),(u,0,x*x/2)) - (5*x**2-11*x**4/8+x**6/24))


if __name__ == "__main__":
    geometry()
    contact()
    transition()
    weak()
    separating_intervals()
    print(f"{done} identities verified over the rationals.")
