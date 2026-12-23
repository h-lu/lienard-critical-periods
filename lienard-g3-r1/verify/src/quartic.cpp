#include "interval.hpp"
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <ctime>
#include <cfenv>
// Box coordinates C=sqrt(2)*L^(3/2), b=(L-s)/L (the b_0 of QUARTIC.md).
// r=sin(theta) in [0,1]. Euler derivative is L d/dL at fixed L-s.
struct Step{
    double r0,r1;
    I r,dr,dr_over_r1,weight;
};
std::vector<Step> mesh(int n){
    // x=1-i/n, r=1-x^2. Refine close to r=0 as well.
    std::vector<Step> vec;
    assert((n&(n-1))==0 && n<=4096);
    double oldx=1.;
    for(int i=1;i<=n;++i){
        double x=1.-double(i)/n;
        double newx;
        // dyadic refinement for the initial arch singularity
        if(i<=n/2) newx=1.-2.*(1.-x)*(1.-x);
        else newx=x;
        double r0=1.-oldx*oldx, r1=1.-newx*newx;
        I dr=I(r1)-r0, r(r0,r1);
        I weight=2.*(I(oldx)-newx)/root(2.-sq(I(newx,oldx)));
        vec.push_back({r0,r1,r,dr,dr/I(r1),weight});
        oldx=newx;
    }
    return vec;
}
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
struct Branch {
    I f=1.,u,v,m,n;
    I value,deriv,ig,idg,ikg;
};
struct Output {I value,deriv;};
Output bound(const std::vector<Step>& rows,I C,I b,bool trace=false){
    const bool weak=C.h<=0.5;
    Branch branches[2];
    I E,E1,value,deriv;
    // u=(f-1)/(sigma*C*r), v=dot f/(sigma*C*r);
    // For weak boxes store m=log(g)/(sigma*C), n=dot log(g)/(sigma*C).
    // Otherwise store the unscaled logarithm and its Euler derivative.
    for(const Step& row:rows){
        I r=row.r;
        I p=1.-sq(r)-b;
        I q=1.5*(1.-sq(r))-0.5*b;
        I rhs,rhs1;
        I local,local1;
        for(int j=0;j<2;++j){
            Branch& a=branches[j];
            I B=j?-C:C;
            I f,u,v;
            if(weak){
                // Integrate the bounded divided difference u, including C=0.
                I z=r*B*p;
                I fr=hull(a.f,I(equilibrium(z.l,false),equilibrium(z.h,true)));
                I ustart=row.r0==0?p/3.:a.u;
                for(int it=0;it<2;++it){
                    a.u=linear(row,ustart,p,2.+inv(fr),u);
                    fr=both(fr,1.+r*B*u);
                }
                f=fr;
                a.f=both(fr,1.+row.r1*B*a.u);
            }else{
                a.f=scalar(row,a.f,r*B*p,f);
                if(row.r0==0){
                    u=hull(p/3.,p/(2.+inv(f)));
                }else{
                    u=(f-1.)/r*(j?-inv(C):inv(C));
                }
            }
            I fi=inv(f),f2=sq(fi);
            I vstart=row.r0==0?q/3.:a.v;
            a.v=linear(row,vstart,q,2.+f2,v);
            I md=u*(fi+f2), nd=2.*v*fi*f2;
            if(!weak && row.r0>0)md=both(md,(1.-f2)/r*(j?-inv(C):inv(C)));
            if(!weak){
                md=md*B;
                if(row.r0>0.)md=both(md,(1.-f2)/r);
                nd=nd*B;
            }
            I m1=a.m+row.dr*md,n1=a.n+row.dr*nd;
            I m=hull(a.m,m1),n=hull(a.n,n1);
            a.m=m1;a.n=n1;
            I g=exp_bound(weak?B*m:m);
            if(weak){
                // Pair cancellation in (Q17).
                I G=m*exprel(B*m);
                rhs=rhs+0.5*sq(u)*fi;
                rhs1=rhs1+0.5*v*md;
                local=local-sq(r)*sq(u)*(2.*fi+f2)+r*md*G;
                local1=local1-2.*sq(r)*u*v*(fi+f2+fi*f2)+r*(nd*G+md*g*n);
            }else{
                I H=both(r*md,1.-f2);
                I H1=r*nd;
                // constant-drift comparison
                // Use the largest possible drift on [0,r1].
                double cap=(1.+row.r1*I(max(0.,(B*(1.-b-I(0.,sq(I(row.r1)).h))).h))).h;
                g=both(g,I(0.,cap));
                a.value=a.value+row.weight*H*g;
                a.deriv=a.deriv+row.weight*(H1+H*n)*g;
                // Integration by parts on the prefix, as in section 5.3.
                if(row.r1<1.){
                    I k=inv(root(1.-sq(r)));
                    I wt=row.weight*sq(k);
                    I kr=row.r1/root(1.-sq(I(row.r1)));
                    I g1=both(exp_bound(m1),I(0.,cap));
                    a.ig=a.ig+wt*g;
                    a.idg=a.idg+wt*g*n;
                    a.ikg=a.ikg+wt*g*(1.+3.*sq(r*k));
                    a.value=both(a.value,kr*g1-a.ig);
                    // fixed-t variation has the sign of the slope of the profile.
                    I replacement=0.5*(kr*g1/(1.-sq(I(row.r1)))-a.ikg);
                    if(!j)a.idg.l=max(a.idg.l,replacement.l);
                    else a.idg.h=min(a.idg.h,replacement.h);
                    assert(a.idg.valid());
                    a.deriv=both(a.deriv,kr*g1*n1-a.idg);
                }
            }
        }
        if(weak){
            I e,e1;
            E=linear(row,row.r0==0?rhs/4.:E,rhs,4.,e);
            E1=linear(row,row.r0==0?rhs1/4.:E1,rhs1,4.,e1);
            local=local+4.*sq(r)*e;local1=local1+4.*sq(r)*e1;
        }
        if(weak){
            value=value+row.weight*local;
            deriv=deriv+row.weight*local1;
        }else{
            value=branches[0].value+branches[1].value;
            deriv=branches[0].deriv+branches[1].deriv;
        }
        if(trace)std::printf("%.9g %.9g %.9g %.9g %.9g %.9g %.9g %.9g %.9g\n",row.r1,
            branches[0].f.l,branches[0].f.h,branches[0].m.l,branches[0].m.h,
            value.l,value.h,deriv.l,deriv.h);
    }
    assert(value.valid()&&deriv.valid());
    return {value,deriv};
}
// The subdivision heuristic has no role in the interval inequalities.
// Log all leaves with exact hexadecimal binary64 endpoints.
static std::FILE *leaves=nullptr;
void accept_box(int side,I C,I b,int n,char kind,Output v){
    if(!leaves)return;
    int rc=std::fprintf(leaves,"%d %a %a %a %a %d %c %a %a %a %a\n",
        side,C.l,C.h,b.l,b.h,n,kind,v.value.l,v.value.h,v.deriv.l,v.deriv.h);
    assert(rc>0);
}
static long long visits=0, countI=0, countD=0, countUn=0, steps=0;
static int depthmax=0;
static std::vector<Step> grid[8];
void prove(I C,I b,int depth,int side){
    ++visits;
    depthmax=max(depthmax,depth);
    double rel=(C.h-C.l)/max(1.,C.h);
    double len=b.h-b.l;
    double mix=(side==1?0.18:0.065);
    if(C.h<=2.)mix=0.27;
    double width=max(mix*rel,len);
    int i=0;
    if(side==1&&C.h>=16.&&b.h>.45&&b.l<.57){
        while(i<6 && width*(64<<i)<0.4)++i;
    }else{
        while(i<3 && width*(64<<i)<0.15)++i;
    }
    Output out;
    while(true){
        if(grid[i].empty())grid[i]=mesh(64<<i);
        out=bound(grid[i],C,b);
        steps+=grid[i].size();
        if(out.value.l>0||out.value.h<0){
            ++countI;
            accept_box(side,C,b,64<<i,'I',out);
            return;
        }
        if((side==1?out.deriv.l>0.:out.deriv.h<0.)&&b.h!=.75&&b.l!=.75){
            ++countD;
            accept_box(side,C,b,64<<i,'D',out);
            return;
        }
        if(i==6||(width*(64<<i)>1.5&&depth<32))break;
        ++i;
    }
    if(depth>=36){
        if(countUn++<10)
            std::printf("unresolved [%.12g,%.12g] [%.12g,%.12g] I [%.9g,%.9g] J [%.9g,%.9g]\n",C.l,C.h,b.l,b.h,out.value.l,out.value.h,out.deriv.l,out.deriv.h);
        if(countUn>32)std::exit(2);
        return;
    }
    if(len>mix*rel){
        double mid=(b.l+b.h)/2.;
        prove(C,I(b.l,mid),depth+1,side);
        prove(C,I(mid,b.h),depth+1,side);
    }else{
        double mid=(C.l+C.h)/2.;
        prove(I(C.l,mid),b,depth+1,side);
        prove(I(mid,C.h),b,depth+1,side);
    }
}
int main(int argc,char**argv){
    static_assert(std::numeric_limits<double>::digits==53);
    assert(std::fegetround()==FE_TONEAREST);
    assert(std::numeric_limits<double>::denorm_min()*1.0>0);
    std::feclearexcept(FE_ALL_EXCEPT);
    if(const char *path=std::getenv("BOX_OUTPUT")){
        leaves=std::fopen(path,"a");
        assert(leaves);
    }
    if(argc==4){
        int side=std::atoi(argv[1]);
        I C(std::atof(argv[2]),std::atof(argv[3]));
        assert((side==1||side==2) && C.l>=0 && C.h>C.l);
        prove(C,side==1?I(0.,.75):I(.75,3.),0,side);
        std::printf("side %d C [%g,%g]: boxes %lld value %lld slope %lld unresolved %lld steps %lld depth %d CPU %.2f\n",side,C.l,C.h,visits,countI,countD,countUn,steps,depthmax,double(std::clock())/CLOCKS_PER_SEC);
        if(leaves)assert(std::fclose(leaves)==0);
        assert(!std::fetestexcept(FE_INVALID|FE_DIVBYZERO|FE_OVERFLOW));
        assert(visits==2*(countI+countD+countUn)-1);
        return countUn?1:0;
    }
    if(argc<6)return 1;
    int n=std::atoi(argv[1]);I C(std::atof(argv[2]),std::atof(argv[3])),b(std::atof(argv[4]),std::atof(argv[5]));
    auto g=mesh(n);
    Output v=bound(g,C,b,argc>6);
    std::printf("%.8g %.8g %.8g %.8g\n",v.value.l,v.value.h,v.deriv.l,v.deriv.h);
}
