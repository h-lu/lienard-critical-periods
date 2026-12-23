#pragma once
// Optional replay only. The original certificate does not depend on this file.
// Set FE_UPWARD for the full pass. Lower endpoints use exact sign reversal.
// Force separate binary64 operations even under inlining.
#include <algorithm>
#include <cassert>
#include <cfenv>
#include <cmath>
#include <limits>

using std::min;
using std::max;

inline double plus_hi(double x, double y) {
    volatile double first=x, second=y, result=first+second;
    return result;
}
inline double times_hi(double x, double y) {
    volatile double first=x, second=y, result=first*second;
    return result;
}
inline double reciprocal_hi(double x) {
    volatile double denominator=x, result=1./denominator;
    return result;
}
// The shared code has two explicit endpoint adjustments outside the operators.
inline double up(double x) { return std::nextafter(x, INFINITY); }
inline double dn(double x) { return std::nextafter(x, -INFINITY); }

struct I {
    double l, h;
    I():l(0),h(0){}
    I(double x):l(x),h(x){}
    I(double x,double y):l(x),h(y){}
    bool valid() const {return l<=h && std::isfinite(l) && std::isfinite(h);}
};

inline I operator-(I x) { return I(-x.h,-x.l); }
inline I operator+(I x, I y) {
    return I(-plus_hi(-x.l,-y.l), plus_hi(x.h,y.h));
}
inline I operator-(I x, I y) { return x+(-y); }
inline double prod_max(I x, I y) {
    if (x.l>=0.) return times_hi(y.h>=0. ? x.h:x.l, y.h);
    if (x.h<=0.) return times_hi(y.l>=0. ? x.h:x.l, y.l);
    return std::max(times_hi(x.l,y.l),times_hi(x.h,y.h));
}
inline I operator*(I x, I y) {
    return I(-prod_max(-x,y), prod_max(x,y));
}
inline I inv(I x) {
    assert(x.l>0.);
    return I(-reciprocal_hi(-x.h),reciprocal_hi(x.l));
}
inline I operator/(I x,I y) {return x*inv(y);}
inline I sq(I x) {
    I y=x*x;
    y.l=std::max(0.,y.l);
    return y;
}
inline I root(I x) {
    assert(x.l>=0.);
    return I(x.l>0.?dn(std::sqrt(x.l)):0.,std::sqrt(x.h));
}
inline I both(I x,I y) {
    I z(max(x.l,y.l),min(x.h,y.h));
    assert(z.valid());
    return z;
}
inline I hull(I x,I y) {return I(min(x.l,y.l),max(x.h,y.h));}
