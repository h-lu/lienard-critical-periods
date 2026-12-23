"""Exact endpoint and margin checks supplementing the analysis.

Only rational operations and integer powers enter these tests.
The printed counts refer to inequalities, not parameter samples.
For extension to half-lines use the monotonicity arguments in the paper.
"""
from fractions import Fraction as F
from math import factorial

if not __debug__:
    raise RuntimeError("Run with assertions enabled")
count = 0


def test(ok):
    global count
    assert ok
    count += 1


def exp_lower(x):
    """Strict lower bound for exp(x), positive rational x."""
    x = F(x)
    assert x > 0
    # Up to a moderate exponent use the positive Taylor terms directly.
    # Rescale larger exponents and truncate repeatedly without floating point.
    j = 1
    while x > 32:
        x /= 2
        j *= 2
    t = acc = F(1)
    for i in range(1, 101):
        t = t*x/i
        acc += t
    if j == 1:
        return acc
    return F(acc.numerator // acc.denominator)**j


def shape():
    # Lower vertical edges for the two right charts.
    test(F(99, 16)**3 < 3**5)
    test(F(111, 32)**5 < 512)
    for Hmax, lower in [(F(15, 2), 4), (10, F(29, 8)), (13, F(25, 8)),
                        (16, F(5, 2)), (18, 2)]:
        for H in [F(99, 16), F(Hmax)]:
            test((lower+H/2)**5 < 512*H**2)
    test(1-1/(1+F(2, 9))**2 == F(40, 121))
    test(1/(1+F(9)) == F(1, 10))
    # If r <= 3b/13 then b < 13/5. The z constraint gives H < 38/5.
    b = F(13, 5)
    test(((1-F(3, 13)**2)*b**2/2)**2 > 3*(1+F(3, 13))*b)
    test((b+F(19, 5))**5 < 32*512)
    for H in (F(6), F(48)):
        test(3*H/4 + 13/(2*H) < 38)
        test(3*H/2 + 13/H < 75)
    test(exp_lower(8) > 2*(75+3)*9)
    # Left chart distances to the axis.
    test(F(99, 16)/2+4 > 6+1)
    test(F(29, 8) >= F(7, 2)+F(1, 8))
    test(F(13, 38)*10 > F(13, 4)+F(1, 8))
    test(F(13, 38)*13 > 4+F(1, 4))
    test(min(F(13, 3)*F(3, 2),10-4) >= F(11, 2)+F(1, 2))
    test(F(9, 2)+F(1, 2) == 5 and 8+1 == 9)
    # At distance H-r > 8 and with r >= 8, 1/q = 1/r + 1/(H-r).
    test(F(1, 8)+F(1, 8) == F(1, 4))
    print("Parameter changes and contact localizations checked.")


def entrance():
    # Gamma on the upper branch at a=1/2 and l=4.
    test(F(79, 75) < F("1.027")**2)
    test((1-F("1.027"))+F(16, 17)*F(4, 23) > F(1, 8))
    test(F(4, 23)**2 < F(1, 33))
    test(4+10+12+6 == 32)
    test(32*8 + F(3, 2)*16**2 == 640)
    # log(s/2) <= s/2-1. The difference s^3/32+s^2/8-(s-2)
    # is positive on [2,3] by the tangent at 2, then increasing.
    test(F(2**3,32)+F(2**2,8)+F(3*2**2,32)+F(2,4)-1 > 0)
    test(F(3*3**2,32)+F(3,4)-1 > 0)
    test(F(5,3)*F(4,7)+F(1,3)*F(4,7)**2 < exp_lower(F(3,2)))
    # The far integral and the polynomial errors for 5 <= n <= 105.
    test(8**2*F(5, 3)**3 < 18**2)
    n = 105
    test(18*n*2*(8*n+F((8*n)**2, 6)+2) < 10**12)
    test(2*2000*n**3+16*5*n*2*n < 10**12)
    test(10**7*n**8+640*(10*n*n)**2 < 10**25)
    test((1+3*10**12+F(3, 2)*10**24+10**25)*F(1,10**50) < F(1,10**10))
    print("Entrance and weighted integral bounds checked.")


def exterior():
    # Constants in the initial outer segment (lambda >= 4).
    a = F(4)
    y = 1/exp_lower(7*a**3/24-1)   # upper bound for Y0/lambda
    test(1+F(6,5)*y+(a/2+F("3.2")/2)/(3*a**2/8)**2 < F("1.11"))
    test(F(10,3)**2 + F(12, 8)+F(1,16)+7*y < 16)
    # d <= 2200 for H <= 48. In the other case lambda > 12.
    test(20*105+48+28 < 2200)
    test(F(20+21*48,4)+F(41,2) < 320)
    test(F(20,12)+84+F(41,2) < 110)
    test(F(110,12) + F(110**2,48) < 1000)
    for a, M, d, sqrt_d in [(F(4), 400, 2200, 47), (F(12), 144000, 1320, 37)]:
        y = 1/exp_lower(7*a**3/24-1)
        test(4*M*a*y < a**2-1)
        test(2*d*16*a**2*y*F(6,5) < F(".04"))
        test(sqrt_d**2 >= d)
        test(2*M*sqrt_d*y*F(6,5) < F(".0011"))
        test(8*a**2*y < a**2-1)
        test(F(48, 30)*a*y**2*F(6, 5) < F(".04"))
    test(1-F(".18") > 0 and (1-F(".18"))**2 > F(2, 3))
    test((F(".60")+F("1.6")/8+F(".0011"))**2 < F(2,3))
    low8 = (2*F(5,6)*8)**8*16*F(".18")**5*F(".60")**12/320
    test(low8 > F("1.4")**8)
    # H >= 48 and H >= 4 lambda force b > 20n.
    test(F(1,6) - F(7,12*16) > F(1,8))
    test(F(48**4,192) > 21*F(5*48,4)+20)
    # Distant-axis concentration.
    test(exp_lower(F(1,6)) > 1)
    e16 = F(591,500)  # exp(1/6) <= 1+1/6+(1/72)/(1-1/18).
    test(1+F(1,6)+F(1,72)*F(18,17) < e16)
    # r+2=n+1; 2/sqrt(lambda)<=1, sqrt(lambda)/X0<=.6.
    t_ratio = (1+F("2.6")/11 + 9*F(6,5)/exp_lower(F(53,3))) / (F("1.9")*12-8*e16)
    test(t_ratio*e16 < F(".13"))
    test(F(1,2)+F(48+2,4) <= 13)
    for a, eta, gamma, root in [(4, F(5,9), F(2,3), F("2.83")),
                                 (8, F(7,12), F(1,2), F(4))]:
        test(root**2 >= 2*a)
        test(root+(eta-2*gamma)*a*a+2*a+2*gamma < 1)
        test(1+2*(eta-2*gamma)*a+2 < 0)
    test(exp_lower(4)*F(".13") > 1)
    # d/t0 >= 40. For u=t0/d, (1+u)^(-1/2) <= 1-u/2+3u^2/8.
    test(1-F(3,4*40) >= F(".98"))
    test((F(".98")*2*F(20,6)*2)**2 * F(".87")**3 / 52 > F("1.4")**2)
    print("Exterior estimates for finite and arbitrarily distant axes checked.")


def tails():
    # Uniform bound for 3/H log(1+H^2/18) by log(1+x^2)<=x.
    test(F(22,7)/F("1.41")+F(3,4) < 4)
    test(F("1.41")**2 < 2)
    test(2+F(52,36) < exp_lower(F(5,4)))
    test(F(13,6)*F(5,4) < (F(39,4)-7)**2)
    # The inequality in (1-u)^(-2) follows for u<=1/sqrt(8)
    # from 2-7u+4u^2>0 there.
    test(F(1,8)<F(5,14)**2)
    test(F(7,10)**2 < F(1,2) and F(7,10)-F(1,6)>F(1,2))
    n = 5
    c = 8*n
    expn = exp_lower(n**3)
    test(F(8,3*c**3)+F(4*9*n,c**4)<F(1,100))
    test(4*n*c**4*(9*n+F(1,5*n**2)) < expn**26*F(1,100))
    # For s>=25, p'/p<=2/s and p>=s.
    test(50 < 4*25**3)
    test(8*n+F(2000,19)*n**2 < expn)
    test(10**65*n**50*10**60 < expn**25)
    for k in (2, 3, 4):
        test(2*(2*c**2)**k/(F(c**2,4)-F(2*k,c)) < 10**8*n**6)
    test(10**12*n**14*100 < expn**26)
    # Weak to strong transition for nonnegative quadratics.
    delta = F(17,64)
    test(144/(5*512**2*delta**5)<F(1,10))
    test((512*F(".49")**3/12-F(".142"))**2/F(".49")>45)
    test(F(".142")**2>F(".02"))
    print("Endpoint, remote section and nonnegative-profile estimates checked.")


def floating_constants():
    # The tail branch for exp is below 2^(-128). On the Taylor branch
    # use exp(1/8) <= 8/7. exprel has still smaller truncation error.
    test(exp_lower(1)>2)
    test(F(8,7)/(8**10*factorial(10)) < F(4,10**16) < F.from_float(5e-16))
    test(F.from_float(.98) <= F(".98"))
    test(F.from_float(1e-10) >= F(1,10**10))
    for M, T, cap in [(20,52,7), (14,17,6), (25,9,6)]:
        test((exp_lower(cap)-1)**2 > 2*T*M**2)
    test(1+8*65536 < exp_lower(24))
    print("Truncation, cap and threshold checks passed.")


if __name__ == "__main__":
    shape()
    entrance()
    exterior()
    tails()
    floating_constants()
    print(count, "rational inequalities verified.")
