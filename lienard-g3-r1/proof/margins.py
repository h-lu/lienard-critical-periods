"""Independent rational endpoint checks for the estimates in Sections 4 and B.

The monotonicity steps are analytic in the manuscript.  Each check below
uses an endpoint, a uniform bound or a coefficient, never a sample orbit.
No interval flow data or previous numerical run is read.
"""
from fractions import Fraction as F
from math import isqrt
from constants import exp_lower


if not __debug__:
    raise RuntimeError("Run with assertions enabled")

count = 0


def certify(condition):
    global count
    assert condition
    count += 1


def lower(x):
    """Lower bound on a nonnegative square root, by integer arithmetic."""
    x = F(x)
    scale = 10**12
    return F(isqrt(x.numerator * scale**2 // x.denominator), scale)


def upper(x):
    return lower(x) + F(1, 10**12)


def quartic_left():
    L = F(192)
    # Section 4.2. Bounds on the omitted terminal term and its derivative.
    certify(10**9 * L**19 < exp_lower(L**3 / 768))
    certify(upper(L / 2) + L**2 / 32 + 2 < (3 * L / 8 - 1)**2 / 2)
    certify((1 - F(1, 192))**-3 < F("1.02")**2)
    # Direct positive Taylor bound for e^(-4/3), using a reciprocal
    # upper estimate from the decreasing geometric tail after term 12.
    term = total = F(1)
    for i in range(1, 13):
        term *= F(4, 3*i)
        total += term
    total += term * F(4, 39)/(1-F(4, 39))
    certify(total < F("3.8") and total * upper(2) * F(".18") < 1)
    loss = F(".51")*(1+2/F(".18"))/L + F("7.6")/L + 487/L**3
    certify(loss < F(".1"))
    certify(F(".9")*F(".18") > F("1.42")/lower(L) + L**-6)
    # The comparison on 0 < s <= L/4 requires only the endpoints
    # s=1 of the two moment bounds, after dividing by sqrt(s) on s>=1.
    certify(F(8, 9)*(1-F(81,113)) > F(".24"))
    for moment, coefficient in [(F("7.8"), F(".43")), (F("4.6"), lower(2)/2)]:
        certify(F("1.42")*moment/L**2 + 36000/L**4 < F(".15")*coefficient/L)
    certify((F(".24")-F(".15")-F("5.5")/L)*F(".43")/L > 2/L**6)
    certify(3*L**2 < F(".42")*exp_lower(7*L**3/1536))
    print("Quartic large left range passed.")


def quartic_right():
    L = F(24)
    s = L/4
    t = L/8
    c = L-t
    tol = F(1, 10**9)
    certify(1000*L**9 < tol*exp_lower(7*L**3/1536))
    # N/s times sqrt(L) decreases in L with s/L fixed.
    certify((s*t+2*upper(2*t))*upper(L) < F(".20")*s*c*lower(c))
    certify((5*s/(96*upper(L))-tol)*lower(c) > F(".04")*(s+1/lower(2*t)))
    certify((F(".1")*s/lower(L)+tol)*upper(c) < F(".15")*5*s/6)
    # log(25) < 13/4. Use both ends of the allowed R-interval
    # separately in R(1-R)^3, or the weaker product of the minima.
    certify(exp_lower(F(13,4)) > 25)
    certify(2*F(".04")*F(".85")**3 > F(".16")**2*(1+F(13,16)))
    Nmax = F(".10")*s/lower(L)
    good = F(".16")/c*(5*s/6)**2
    bad = (Nmax+tol)/(3*s*t/4)**2 + tol + F("1.1")*s/(2*c*lower(c)) + 4*Nmax/s
    certify(good*L/s**2 > F(".126") and bad*L/s**2 < F(".084"))
    certify(2*24**3 < 192**2 and 2*192**3 < 4096**2)
    print("Quartic large right range and overlap passed.")


def upwards():
    # The rows U and R in Appendix B, with c=1-tau.
    for k,t,m,s,lo,hi,gamma in [
        (F(512),F(1,16),F(".11"),F(3,16),F(".03"),F(".08"),F(".12")),
        (F(2048),F(1,32),F(3,64),F(5,64),F(".014"),F(".05"),F(".08"))]:
        c = 1-t
        certify(F(".6")*s >= m)
        certify(exp_lower(m*m*k*k*t-1) > k**25)
        Xmin = F(".6")*k*s
        a = m*k*t
        W = 1/(2*c*lower(c))
        Nmax = W*(k*s*t+2*upper(2*t))
        certify(1-upper(c)-k**-10/Xmin > lo)
        certify(upper(c)*(Nmax+k**-10)/Xmin < hi)
        # Minimum of u^(5/8) (1-u)^(3/2) is at one of the ends.
        for u in (lo,hi):
            certify(16*u**5*(1-u)**12 > (c*gamma)**8)
        certify(F(3,2)*a**2 > 1 and Xmin*gamma > W*(1+k**-24/Xmin)+k**-10/Xmin)
    print("Boundary rows U and R passed.")


def downwards():
    k = F(32768)
    delta = F(1,1024)
    t = F(3,5)
    d = 4*delta
    c = 1-t
    certify(delta**3*k**2 == 1)
    certify(F(".2")*k*k/1024 > 300 and 2*k**24 < exp_lower(300))
    # s <= 0. Compare the m-term and the other terms with the
    # two individual lower bounds for the terminal variation.
    certify(exp_lower(F(1,3)) > F("1.39"))
    # e^(1/3) <= 1+1/3+1/18+(1/162)/(1-1/12).
    exp_third = 1+F(1,3)+F(1,18)+F(1,162)*F(12,11)
    certify(exp_third < F("1.4"))
    certify(1/(4*exp_third) > F(".17") and 1/(upper(8)*exp_third) > F(".24"))
    ratio = F("1.16")*d/F(".17") + (F("1.16")*k*d**2+upper(2*d))/(F(".24")*32)
    certify(ratio < F(".3"))
    certify(exp_third*32/(k*k*d*d) < F(".01"))
    certify(F(".6")*F(".24")*32 > F("2.2")+k**-10)
    # s > 0. For D, test the top endpoint s=3/16 after monotonicity.
    s = F(3,16)
    t0 = F(2,5)+s/2
    t1 = t0-F(1,40)
    for h in (F(-5,32),F(5,4)):
        certify(s*t1-(1+h*s)*t1**2/2+h*t1**3/3 < 0)
    for u in (t0, F(1)):
        # Minimum over s occurs at the largest s in both expressions
        # for the upper endpoints t0(s) and 1.
        certify((1-F(5,4)*s)*(u-s)**2/2-F(5,4)*(u-s)**3/3 > F(".01"))
    certify(F(".02")*k*k/1024 > 300 and 9*k**25 < exp_lower(300))
    certify(16*10**6/k**2 < F(".2"))
    certify(F(".96")-F(".8")*(F(".96")+F("2.5")*delta) >= F(".18"))
    certify(F(".18")/delta-F(".2") > F(".17")/delta)
    certify(F(".51")*(2+F(".58")+3*F("1.87")) <= 11*F(".38"))
    certify((1/lower(c)-1)*exp_third*F(".64") < F(".53"))
    certify(12 < (1-F(".53"))*30)
    certify(F(".64")*9*k*4/(F(".01")*k)**3 < F(".03"))
    certify(F(".17")/(delta*30) > F("3.75")+F(".2")+F(".03")+F(".001"))
    print("Boundary rows D and L passed.")


def nonnegative_quadratic():
    k = F(512)
    u = F(17,64)
    # Appendix B, scaled strength >=4096. X_c and the density bound.
    certify(F(9,10)**2 > 2*u)
    integral = upper(u)*(upper(u/(1-u))+1) + upper(2) - 1/upper(1-u)
    certify(F(10,9)*integral < F("1.2"))
    certify(lower(2)*(1-(96/k)**2) > F("1.36"))
    certify(8*32*k*100 < exp_lower(45))
    print("Nonnegative sextic profiles at high strength passed.")


def separated_roots():
    # Right-hand transfer. Bounds for the very small correction N-N_0.
    d = F(181)
    a = 2*d*128**2
    b = 2*d*128**3
    c = 2*d*128**4
    C,E = 2*b,(2*b)**2+6*c
    R, Ry, Ryy = 1+a, C*(1+a), (C**2+E)*a+6*C*b+6*c
    certify(R < 7*10**6 and Ry < 2*10**16 and Ryy < 5*10**25)
    X = F(1,2**96)
    q0 = X*R
    q1 = X*(128*R+X*Ry)
    q2 = X*((8192+F(3,2)*128**2)*R+3*X*128*Ry+X**2*Ryy)
    certify(2*d*(q0+q1+q2) < F(1,10**13))
    # Uniform upper bound on the loss in N''-1.5(N')^2/N-N*S.
    e = F(1,10**13)
    u = F(1,2)
    change = e*(1+8192)+F(3,2)*(e*(8192+e)/(u-e)+4096**2*e/(u*(u-e)))
    certify(change < F(".001"))
    # The correction at w=3 for the lower branch.
    H = F(48)
    y = F("4.10")
    certify(F(9,2)-9/H-F(1,2)+1/(upper(2)+2) > y)
    certify(F("40.5") < F("2.4")*H)
    certify((-3+9/H)/y+3/(2*y*y) < F("-.59"))
    # Large H. For lambda>=4 the following decrease after division by
    # the relevant powers of lambda. Keep a lower bound for e^8.
    H = F(128)
    L = F(4)
    certify(16/L**4+2/H+36*L**2/exp_lower(L**3/8) < F(".9")*L/2)
    certify(6*L+1+216/L**2 < L**4/4)
    certify(40*H*(1000*H)**3*X < F(5,10**9))
    certify(120*H*(1000*H)**4*X**2 < F(1,10**16))
    certify(20*H*X*10**5 < F(1,10**18))
    for H,c,a0 in [(F(48),F(10),F(38)),(F(128),F(12),F(60))]:
        j2 = 2*16**2/(64-4/c)
        j3 = 2*16**3/(64-6/c)
        certify(1-2/(c*a0)-j2/(2**26) > F(".99"))
        certify(16/(c*a0**2) < F(".002"))
        certify((512*(1+j2)+8*2*j3*(1+j2)/2**96)/2**26 < F(".001"))
    print("Long transfer, curvature and left section error margins passed.")


def separating_intervals():
    low, mid, high = F(16,13), F(13,10), F(4,3)
    certify(low < mid < high and 1-1/low == F(3,16) and 1-1/high == F(1,4))
    certify(high/(1+10-2*high) == F(4,25))
    v = 1-1/mid
    certify(v+F(4,25)*v*v < F(1,4))
    certify(high < F(10,4) and 5 <= F(10,2))
    w = 1-F(10,11)
    certify(w-w*w == F(10,121) and F(10,121) > F(5,64))
    certify(F(11,10) < F(16,13) and F(11,10)/(F(11,10)-F(1,10)) <= F(5,4))
    certify((3*11)**2-32*10 == 769)
    print("Root-chart overlaps and sharp example passed.")


if __name__ == "__main__":
    quartic_left()
    quartic_right()
    upwards()
    downwards()
    nonnegative_quadratic()
    separated_roots()
    separating_intervals()
    print(count, "additional rational inequalities verified.")

