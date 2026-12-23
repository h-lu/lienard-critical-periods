#pragma once
// Basic binary64 intervals. No transcendental library functions are assumed.
// One extra representable number at either end for round-to-nearest operations.
#ifdef NDEBUG
#error "The inequalities in this certificate require active assertions."
#endif
#include <cassert>
#if defined(DIRECTED)
#include "directed.hpp"
#else
#include <cmath>
#include <cstdint>
#include <cstring>
#include <algorithm>
#include <limits>
using std::min;
using std::max;
static_assert(std::numeric_limits<double>::is_iec559 && sizeof(double)==8);

inline double up(double a){
#ifdef EXTRA_PADDING
    double infinity=std::numeric_limits<double>::infinity();
    return std::nextafter(std::nextafter(a,infinity),infinity);
#else
    if(a==0) return std::numeric_limits<double>::denorm_min();
    uint64_t u;
    std::memcpy(&u,&a,8);
    u += a>0 ? 1 : uint64_t(-1);
    std::memcpy(&a,&u,8);
    return a;
#endif
}
inline double dn(double a){return -up(-a);}

struct I {
    double l,h;
    I():l(0),h(0){}
    I(double a):l(a),h(a){}
    I(double a,double b):l(a),h(b){}
    bool valid()const{return l<=h&&std::isfinite(l)&&std::isfinite(h);}
};
inline I operator-(I a){return {-a.h,-a.l};}
inline I operator+(I a,I b){return {dn(a.l+b.l),up(a.h+b.h)};}
inline I operator-(I a,I b){return {dn(a.l-b.h),up(a.h-b.l)};}
inline I operator*(I a,I b){
    double x=a.l*b.l,y=a.l*b.h,z=a.h*b.l,t=a.h*b.h;
    return {dn(min(min(x,y),min(z,t))),up(max(max(x,y),max(z,t)))};
}
inline I operator*(double a,I b){return a>=0?I(dn(a*b.l),up(a*b.h)):I(dn(a*b.h),up(a*b.l));}
inline I operator*(I b,double a){return a*b;}
inline I inv(I a){assert(a.l>0);return {dn(1/a.h),up(1/a.l)};}
inline I operator/(I a,I b){return a*inv(b);}
inline I sq(I a){
    return {a.l<=0&&a.h>=0?0:dn(min(a.l*a.l,a.h*a.h)),up(max(a.l*a.l,a.h*a.h))};
}
inline I root(I a){assert(a.l>=0);return {a.l==0?0:dn(std::sqrt(a.l)),up(std::sqrt(a.h))};}
inline I both(I a,I b){
    I c(max(a.l,b.l),min(a.h,b.h));assert(c.valid());return c;
}
inline I hull(I a,I b){return {min(a.l,b.l),max(a.h,b.h)};}
#endif
// monotone exp. For |x/1024|<=1/8, degree 9 with <4e-16 error (10! denominator).
inline I exp_point(double x){
    if(x<=-128)return I(0.,0x1p-128);
    assert(x<=128);
    I y=I(x)*0x1p-10;
    I f=1.;
    for(int i=9;i>=1;--i)f=1.+y*f/double(i);
    f=f+I(-5e-16,5e-16);
    for(int i=0;i<10;++i)f=sq(f);
    return f;
}
inline I exp_bound(I x){
    return {exp_point(x.l).l,exp_point(x.h).h};
}
inline I exprel_point(double x){
    if(std::abs(x)<0.125) {
        I f=1.;
        for(int i=10;i>=2;--i)f=1.+x*f/double(i);
        return f+I(-5e-16,5e-16);
    }
    return (exp_point(x)-1.)*(x<0?-inv(I(-x)):inv(I(x)));
}
inline I exprel(I x){
    return {exprel_point(x.l).l,exprel_point(x.h).h};
}
