#include "interval.hpp"
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <ctime>
#include <cfenv>
// Basic chart P(1-t)=C (1-b-t)(1-h t)/sqrt(2). Mesh and scalar comparison from round I.
// r=sin(theta) in [0,1]. Euler derivative is L d/dL at fixed r.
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
struct Output {I value,deriv; int cut=0;};
// Test at a fixed dimensional cut c, with z scaled to 1.
bool cut_test(Branch* a,double x,I C,I b,I h,int side) {
    int j=side==2, i=1-j;
    I r=x,t=sq(r),c=1.-t, rc=root(c), K=inv(rc), R=root(I(2.));
    // Z is sqrt(2) times the unscaled endpoint variation.
    I Z[2], beta[2];
    for (int l=0;l<2;l++) {
        Z[l]=exp_bound(a[l].m)/r;
        beta[l]=a[l].n-.5-.5*c/(t*sq(a[l].f));
    }
    if(Z[j].l<=0)return false;
    I ig=a[0].ig+a[1].ig,idg=a[0].idg+a[1].idg;
    if((K*(Z[0]+Z[1])-ig).h<0.)return true;
    I M=C/R*max(b.h,1.)*max(1.,(1.-h).h); // absolute forcing bound
#ifdef LEFT_CHART
    M=4.*C/R;
#endif
    I B=hull(inv(a[i].f*r*R),M); // upper bound needed only
    I Lo(-2.*B.h,K.h); // by integral of r'<=B^2, mass at most 1
    I Lj=(ig-Z[i]*Lo)/Z[j];
    if(Lj.l>K.h)return true;
    I E=(1.+beta[j])*ig-idg-.5*K*(Z[0]+Z[1]);
    if(j==0) {
        I ell=rc*Lj;
        if(ell.l<=0.||ell.h>=1.)return false;
        // ell^(5/8) = sqrt(ell)*eighth root(ell)
        I low=R*root(ell)*root(root(root(ell)))*(1.-ell)*root(1.-ell)/c;
        I correction=Z[i]*(beta[i]-beta[j]+I(0.,(Z[i]/R*2.*B).h))*Lo;
        I direct=sq(Z[j])/R*low+correction+E;
        if(direct.l>0.)return true;
        // Cancellation of U on a prefix of nonnegative physical slope.
        #ifdef RIGHT_CHART
        if((1.-2.*h*t).l>=0.) {
#else
        if((1.+h*(1.-b-2.*I(0.,t.h))).l>=0.) {
#endif
            I improved=-(Z[j]+Z[i])*.5*K/c+(1.5-.5/(t*sq(a[j].f)))*ig;
            if((sq(Z[j])/R*low+correction+improved).l>0.)return true;
        }
        return false;
    }
    if(c.h>b.l)return false;
    I y=R*r*a[j].f;
    if(h.h>1.)y=y-.5*C/R*b*sq(I(h.h)-1.)/I(h.h);
    if(y.l<=0.)return false;
    I floor=K-2.*rc/sq(y);
    if(Lj.h<floor.l)return true;
    I upper=4.*rc/(y*sq(y));
    I correction=Z[i]*(beta[i]-beta[j])*Lo+sq(Z[i])/R*4.*sq(B);
    I direct=E+correction+sq(Z[j])/R*upper;
    return direct.h<0.;
}


Output bound(const std::vector<Step>& rows,I C,I b,I h,int side,bool trace=false){
    // The divided differences also reduce overestimation when the forcing changes sign.
    bool weak=C.h<=.5;
    if(!weak&&C.h<=16.) {
        weak=true;
        for(int i=0;i<8;i++){
            I t(.125*i,.125*(i+1));
            #ifdef RIGHT_CHART
            if((sq(C*(1.-b-t+h*sq(t)))*t).h>1.44)weak=false;
#elif defined(LEFT_CHART)
            if((sq(C*(1.-b-t-h*sq(t)))*t).h>1.44)weak=false;
#else
            if((sq(C*(1.-b-t)*(1.-h*t))*t).h>1.44)weak=false;
#endif
        }
    }
    Branch branches[2];
    I E,E1,value,deriv;
    // u=(f-1)/(sigma*C*r), v=dot f/(sigma*C*r);
    // For weak boxes store m=log(g)/(sigma*C), n=dot log(g)/(sigma*C).
    // Otherwise store the unscaled logarithm and its Euler derivative.
    for(const Step& row:rows){
        I r=row.r;
        I t=sq(r), v=1.-t, factor=1.-h*t;
        I p=(v-b)*factor;
        I slope=factor+h*(v-b);
        #ifdef RIGHT_CHART
        p=v-b+h*sq(t);
        slope=1.-2.*h*t;
#elif defined(LEFT_CHART)
        p=v-b-h*sq(t);
        slope=1.+2.*h*t;
#endif
        I q=0.5*p+v*slope;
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
            if(!weak) {m1.h=min(m1.h,24.);assert(m1.valid());}
            I m=hull(a.m,m1),n=hull(a.n,n1);
            a.m=m1;a.n=n1;
            I g=exp_bound(weak?B*m:m);
            if(weak){
                // Pair cancellation in (C5).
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
                double cap=(1.+row.r1*I(max(0.,(B*(1.-b-I(0.,sq(I(row.r1)).h))*(1.-h*I(0.,sq(I(row.r1)).h))).h))).h;
#ifdef RIGHT_CHART
                I T(0.,sq(I(row.r1)).h);
                cap=(1.+row.r1*I(max(0.,(B*(1.-b-T+h*sq(T))).h))).h;
#elif defined(LEFT_CHART)
                I T(0.,sq(I(row.r1)).h);
                cap=(1.+row.r1*I(max(0.,(B*(1.-b-T-h*sq(T))).h))).h;
#endif
                g=both(g,I(0.,cap));
                a.value=a.value+row.weight*H*g;
                a.deriv=a.deriv+row.weight*(H1+H*n)*g;
                // Integration by parts on the prefix, as in (C3).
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
                    #if defined(RIGHT_CHART)
                    if((1.-2.*h*sq(I(row.r1))).l>=0.)
#elif !defined(LEFT_CHART)
                    if((1.+h*(1.-b-2.*I(0.,sq(I(row.r1)).h))).l>=0.)
#endif
                    {
                        if(!j)a.idg.l=max(a.idg.l,replacement.l);
                        else a.idg.h=min(a.idg.h,replacement.h);
                    }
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
        if(!weak&&C.h>=4.&&row.r1<1.&&row.r1>=0.125&&
           (int(&row-rows.data())%8==7 || row.r1==.75) && cut_test(branches,row.r1,C,b,h,side))return {value,deriv,1};
        if(trace)std::printf("%.9g %.9g %.9g %.9g %.9g %.9g %.9g %.9g %.9g\n",row.r1,
            branches[0].f.l,branches[0].f.h,branches[0].m.l,branches[0].m.h,
            value.l,value.h,deriv.l,deriv.h);
    }
    assert(value.valid()&&deriv.valid());
    return {value,deriv};
}
static long long steps, visits, signs, slopes, cuts, unres;
static int dmax,deepest;
static std::vector<Step> grids[9];
static std::FILE *leaves;
static void prove(I C,I b,I h,int side,int d) {
    ++visits;
    dmax=max(d,dmax);
    double wc=(C.h-C.l)/max(1.,C.h), wb=b.h-b.l, wh=h.h-h.l;
    double mix=C.h<=2?.30:(side==1?.16:.065);
    double mh=side==1?.23:.13;
    if(C.h<4)mh=.22;
    if(C.h<=8.)mix=.08;
    if(C.h<=4.)mix=.06;
    double width=max(max(mix*wc,wb),mh*wh);
    int k=0;
    while(k<4&&width*(64<<k)<.12)++k;
    Output out;
    char kind='?';
    while(true){
        if(grids[k].empty())grids[k]=mesh(64<<k);
        out=bound(grids[k],C,b,h,side);
        steps+=grids[k].size();
        if(out.cut){kind='C';cuts++;break;}
        if(out.value.h<0.||out.value.l>0.){kind='V';signs++;break;}
        if(side==1?out.deriv.l>0.:out.deriv.h<0.){kind='D';slopes++;break;}
        if(k==6||(width*(64<<k)>1.5&&d<40))break;
        ++k;
    }
    if(kind!='?'){
        deepest=max(k,deepest);
        if(leaves)assert(std::fprintf(leaves,"%d %a %a %a %a %a %a %d %c\n",side,C.l,C.h,b.l,b.h,h.l,h.h,k,kind)>0);
        return;
    }
    if(d>=54){
        printf("unresolved: %d C %.12g %.12g b %.12g %.12g h %.12g %.12g: %.8g %.8g  %.8g %.8g\n",side,C.l,C.h,b.l,b.h,h.l,h.h,out.value.l,out.value.h,out.deriv.l,out.deriv.h);
        if(++unres>6)std::exit(2);
        return;
    }
    auto mid=[](I a){return (a.l+a.h)*.5;};
    if(width==wb){
        prove(C,I(b.l,mid(b)),h,side,d+1);
        prove(C,I(mid(b),b.h),h,side,d+1);
    }else if(width==mh*wh){
        prove(C,b,I(h.l,mid(h)),side,d+1);
        prove(C,b,I(mid(h),h.h),side,d+1);
    }else{
        prove(I(C.l,mid(C)),b,h,side,d+1);
        prove(I(mid(C),C.h),b,h,side,d+1);
    }
}
#ifndef REPLAY
int main(int argc,char**argv){
    assert(std::fegetround()==FE_TONEAREST);
    std::feclearexcept(FE_ALL_EXCEPT);
    if(const char *path=std::getenv("BOX_OUTPUT")){
        leaves=std::fopen(path,"a");
        assert(leaves);
    }
    assert(argc>=4);
    int side=std::atoi(argv[1]);
    I C(std::atof(argv[2]),std::atof(argv[3]));
    I h(0.,1.),b=side==1?I(0.,.8125):I(.8125,3.);
    if(argc>=6)h=I(std::atof(argv[4]),std::atof(argv[5]));
    if(argc>=8)b=I(std::atof(argv[6]),std::atof(argv[7]));
    if(argc>8){
        auto v=bound(mesh(atoi(argv[8])),C,b,h,side,argc>9);
        printf("%.9g %.9g %.9g %.9g %d\n",v.value.l,v.value.h,v.deriv.l,v.deriv.h,v.cut);
        return 0;
    }
    assert((side==1||side==2)&&C.l>=0.&&C.h>C.l&&C.h<=65536.&&h.l>=-1.&&h.h<=1.25&&b.l>=0.&&b.h<=4.);
#ifdef RIGHT_CHART
    assert(side==1&&b.l>=.5&&b.h<=.921875&&h.l>=.5&&h.h<=1.);
#elif defined(LEFT_CHART)
    assert(side==2&&b.l>=.75&&b.h<=3.&&h.l>=0.&&h.h<=.5);
#endif
    prove(C,b,h,side,0);
    printf("%d C [%g,%g], h [%g,%g], b [%g,%g] visits %lld V %lld D %lld C %lld unresolved %lld depth %d k %d CPU %.2f\n",side,C.l,C.h,h.l,h.h,b.l,b.h,visits,signs,slopes,cuts,unres,dmax,deepest,double(std::clock())/CLOCKS_PER_SEC);
    if(leaves)assert(std::fclose(leaves)==0);
    assert(!std::fetestexcept(FE_INVALID|FE_DIVBYZERO|FE_OVERFLOW));
    assert(visits==2*(signs+slopes+cuts+unres)-1);
    return unres?1:0;
}
#endif
