#pragma once
// Scalar comparisons from the frozen second round, src/sextic.cpp.
#include "interval.hpp"
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <cfenv>
// Uniform dyadic cells for the square-root distance variable.
struct Step{
    double r0,r1;
    I r,dr,dr_over_r1;
};
// ∫(s/r1)^k ds/s, s between r0 and r1, for k>=1.
inline I atten(const Step& a,I k){
    I d=a.dr_over_r1;
    assert(k.l>=1.);
    if(a.r0==0.)return inv(k);
    I ans((d/(1.+(k-1.)*d)).l,min(d.h,up(1./k.l)));
    // convex/concave Bernoulli bounds via Taylor on [1-d,1].
    if(k.h*d.h<0.4 && d.h<0.4){
        I remainder=(k-1.)*(k-2.)*sq(d)/6.;
        // x^(k-3) at an intermediate point
        I m(max(0.,(1.-k*d).l),inv(sq(1.-d)).h);
        I t=d*(1.-(k-1.)*d*0.5+remainder*m);
        ans=both(ans,t);
    }
    return ans;
}
// Enclose y solving r y'=p-k y. y0 is the starting enclosure.
// The variation formula for y-y0 gives a separate comparison at each end.
inline I linear(const Step& a,I y0,I p,I k,I &all){
    I E=atten(a,k);
    I left=p-y0.l*k, right=p-y0.h*k;
    I end(y0.l+(left*E).l,y0.h+(right*E).h);
    end={dn(end.l),up(end.h)};
    all=hull(y0,end);
    return end;
}
// r f' = 1/f-f+r*forcing. Enclose both endpoint and range.
// Each endpoint uses its own initial value and an equilibrium bound.
inline double equilibrium(double p,bool upper){
    I disc=root(4.+sq(I(p)));
    I v=p>=0 ? (disc+p)*0.5 : 2./(disc-p);
    return upper?v.h:v.l;
}
inline I scalar(const Step& a,I f0,I p,I &all){
    I eq(equilibrium(p.l,false),equilibrium(p.h,true));
    auto one=[&](double v,bool upper){
        I f=hull(I(v),eq);
        I src=p+inv(I(v))-v;
        I y=I(v)+src*atten(a,1.+inv(v*f));
        return upper ? min(y.h,f.h) : max(y.l,f.l);
    };
    I end(one(f0.l,false),one(f0.h,true));
    all=hull(f0,end);
    assert(end.l>0&&end.valid());
    return end;
}
inline double mag(I x){return max(x.h,-x.l);}
inline I pm(double x){return I(-x,x);}
inline bool nz(I x){return x.l>0.||x.h<0.;}
void init(){
#ifdef DIRECTED
    assert(std::fesetround(FE_UPWARD)==0);
    assert(plus_hi(1.,0x1p-54)==up(1.));
    assert(times_hi(0x1p-1022,0x1p-53)==std::numeric_limits<double>::denorm_min());
    assert(times_hi(-0x1p-1022,0x1p-53)==0.);
#else
    assert(std::fegetround()==FE_TONEAREST);
    assert(std::numeric_limits<double>::denorm_min()>0.);
#endif
    std::feclearexcept(FE_ALL_EXCEPT);
}
void finish(){ assert(!std::fetestexcept(FE_OVERFLOW|FE_DIVBYZERO|FE_INVALID)); }
