// Cubic arch in the second scaling of a triple root.
// Only the elementary interval and mesh primitives are shared.
#define REPLAY
#include "sextic.cpp"
struct State {
    I f=1., u, v, m, n, n2;
};
struct Moment {
    I a, ap, y, yp, l, l2, h, h2;
};
struct Triple { I K, K1, K2; };
std::vector<Step> uniform(int n){
    std::vector<Step> g;
    assert(n>=32 && n<=16384 && !(n&(n-1)));
    for(int i=0;i<n;i++){
        double u=double(i)/n,w=double(i+1)/n;
        g.push_back({u,w,I(u,w),I(w-u),I(w-u)/I(w),0.});
    }
    return g;
}
Triple enclose(const std::vector<Step>& rows,I S,I v){
    State z[2];
    std::vector<Moment> table;
    table.reserve(rows.size());
    for(auto& row:rows) {
        I r=row.r,t=8.*sq(r),p=S+t*(2.*v+t),d=-2.*(v+t);
        Moment w;
        for(int j=0;j<2;j++){
            double B=j?-4.:4.;
            auto& o=z[j];
            I f,u,w2;
            o.f=scalar(row,o.f,B*r*p,f);
            I fi=inv(f),f2=sq(fi),f3=fi*f2;
            o.u=linear(row,row.r0==0?d/3.:o.u,d,2.+f2,u);
            o.v=linear(row,row.r0==0?I(2.)/3.:o.v,2.+2.*B*r*sq(u)*f3,2.+f2,w2);
            I dm=row.r0==0?B*hull(p/3.,p/(2.+fi))*(fi+f2):(1.-f2)/r;
            I dn1=2.*B*u*f3,dn2=2.*B*w2*f3-96.*r*sq(u)*sq(f2);
            I m=o.m+row.dr*dm,n=o.n+row.dr*dn1,n2=o.n2+row.dr*dn2;
            I g=exp_bound(hull(o.m,m));
            I a=hull(o.n,n),b=hull(o.n2,n2);
            o.m=m;o.n=n;o.n2=n2;
            if(j==0) {
                I x=B*r*u*fi,x2=B*r*w2*fi;
                w.a=2.*(2.*v+t)*g*f2;
                w.ap=-4.*g*f2;
                w.l=a-2.*x;w.l2=b-2.*x2+2.*sq(x);
                assert(m.valid());
            } else {
                w.y=8.*(v+t)*g; w.yp=-8.*g;
                w.h=a;w.h2=b;
            }
        }
        table.push_back(w);
    }
    auto& a=z[0];
    I X=exp_bound(a.m)*.25;
    X.l=max(X.l,max(.47,S.l));assert(X.valid());
    I m0,m1,m2;
    for(const Moment& w:table) {
        I l=w.l-a.n,h=w.h-a.n;
        m0=m0+(w.a+w.y);
        m1=m1+(w.ap+w.a*l+w.yp+w.y*h);
        m2=m2+(2.*w.ap*l+w.a*(sq(l)+w.l2-a.n2)+
                2.*w.yp*h+w.y*(sq(h)+w.h2-a.n2));
    }
    I dt=rows.front().dr/X;
    // Relative error of X_infinity/X(8) and its log derivatives.
    I Q2=16.*a.v;
    double q0=max(0.,Q2.h);
    I R=I(1.-0x1p-14,1.);
    I u(-.00007,.00007);
    double bound=(54.*I(q0)/(8.*16777216.)+302.*I(1.)/2097152.).h;
    I u2(-bound,bound);
    // The omitted fast moment is <= 3/512+27/(4*4096).
    I tail(0.,.0076);
    I e1(-1.76,1.76);
    I e2=I(-1.,1.)*(sq(e1)+bound+6.*(I(q0)+24.)/512.+1.125+.0625);
    I tiny(-1.e-60,1.e-60);
    I A=S*R-dt*m0-tail+tiny;
    I B=(-2.*v+S*u)*R-dt*m1-tail*e1+tiny;
    I C=(2.-4.*v*u+S*(sq(u)+u2))*R-dt*m2-tail*e2+tiny;
    assert(A.valid()&&B.valid()&&C.valid());
    return {A,B,C};
}
static std::vector<Step> base[9];
static long long counts[4];
static int largest;
void partition(I S,I v,int depth){
    if(S.h<(2.*sq(v)).l){counts[0]++;return;}
    double ws=S.h-S.l,wv=v.h-v.l,width=max(ws,wv*2.);
    int i=0;
    while(i<6&&width*(64<<i)<2.)i++;
    for(;;){
        if(base[i].empty())base[i]=uniform(64<<i);
        auto q=enclose(base[i],S,v);
        int reason=(q.K.l>0||q.K.h<0)?1:
                   ((q.K1.l>0||q.K1.h<0)?2:(q.K2.l>0?3:0));
        if(reason){counts[reason]++;largest=max(largest,i);return;}
        if(i==8||width*(64<<i)>8.)break;
        ++i;
    }
    if(depth>36){
        std::fprintf(stderr,"unresolved S=%.10g v=%.10g\n",S.l,v.l);
        std::exit(2);
    }
    if(ws>=wv*2.){
        double m=(S.l+S.h)*.5;
        partition(I(S.l,m),v,depth+1);
        partition(I(m,S.h),v,depth+1);
    }else{
        double m=(v.l+v.h)*.5;
        partition(S,I(v.l,m),depth+1);
        partition(S,I(m,v.h),depth+1);
    }
}
int main(int argc,char**argv){
#ifdef DIRECTED
    assert(std::fesetround(FE_UPWARD)==0);
#else
    assert(std::fegetround()==FE_TONEAREST);
#endif
    std::feclearexcept(FE_ALL_EXCEPT);
    if(argc==6){
        auto q=enclose(uniform(atoi(argv[5])),I(atof(argv[1]),atof(argv[2])),I(atof(argv[3]),atof(argv[4])));
        printf("K %.7g %.7g  K1 %.7g %.7g  K2 %.7g %.7g\n",q.K.l,q.K.h,q.K1.l,q.K1.h,q.K2.l,q.K2.h);return 0;
    }
    partition(I(0.,4.),I(0.,1.5),0);
    printf("excluded %lld K %lld K1 %lld K2 %lld maximum mesh %d\n",counts[0],counts[1],counts[2],counts[3],64<<largest);
    assert(!std::fetestexcept(FE_INVALID|FE_DIVBYZERO|FE_OVERFLOW));
}
