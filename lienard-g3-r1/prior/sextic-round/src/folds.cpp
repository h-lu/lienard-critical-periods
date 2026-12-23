#ifndef REPLAY
#define REPLAY
#endif
#include "sextic.cpp"
// Oriented double-zero test on normalized sextic profiles.
struct JetState {
 I vk,va,nk,na,ik,ia,d2,da;
};
struct Data { I value,deriv,curv,partial; };
inline I exact_quadratic(I x, double v,double a,double b){
    // a*x*x-b*x. v may be any reference value (a,b are dyadic).
    return both(a*sq(x)-b*x,a*sq(x-v)+(2.*a*I(v)-b)*x-a*sq(I(v)));
}
template<bool jet>
Data check(const std::vector<Step>& rows,I s,I A,I z,bool trace=false){
    I C=s*root(z);
    bool weak=s.l==0.;
    if(!weak&&C.h<=32.&&s.h<=4.){
        weak=true;
        for(int i=0;i<8;i++){
            I t(.125*i,.125*(i+1));
            if((sq(C*(A-1.+sq(z*(1.-t)-1.)))*t).h>((A.h<=1.15&&z.h<=2.25)?40.:2.25))weak=false;
        }
    }
    if(s.l==0.&&C.h*max(2.,z.h*z.h)>8.)return {};
    JetState extras[2];
    I Eka,Ek2,curv,partial;
    Branch branches[2];
    I E,E1,value,deriv;
    // u=(f-1)/(sigma*C*r), v=dot f/(sigma*C*r);
    // For weak boxes store m=log(g)/(sigma*C), n=dot log(g)/(sigma*C).
    // Otherwise store the unscaled logarithm and its Euler derivative.
    for(const Step& row:rows){
        I r=row.r;
        I t=sq(r), x=z*(1.-t);
        I p=A-1.+sq(x-1.);
        I q=.5*A+exact_quadratic(x,.6,2.5,3.);
        I q2=.25*A+exact_quadratic(x,.36,6.25,4.5);
        I rhsa,rhs2,loca,loc2;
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
            JetState& extra=extras[j];
            I va,vk,na,nk,nda,ndk;
            if(jet){
                I source2=q2+2.*B*r*sq(v)*fi*f2;
                extra.vk=linear(row,row.r0==0?q2/3.:extra.vk,source2,2.+f2,vk);
                #ifdef STRENGTH
                I sourcea=p; // rho times partial_rho, with the evaluation C frozen
#else
                I sourcea=1.; // partial_a
#endif
                extra.va=linear(row,row.r0==0?sourcea/3.:extra.va,sourcea,2.+f2,va);
                nda=2.*va*fi*f2;
                ndk=2.*vk*fi*f2-6.*B*r*sq(v)*sq(f2);
                if(!weak){nda=nda*B;ndk=ndk*B;}
                I na1=extra.na+row.dr*nda,nk1=extra.nk+row.dr*ndk;
                na=hull(extra.na,na1);nk=hull(extra.nk,nk1);
                extra.na=na1;extra.nk=nk1;
            }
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
                if(jet){
                    I Q=fi+f2+fi*f2,Qd=-B*r*v*(f2+2.*fi*f2+3.*sq(f2));
                    rhsa=rhsa+.5*va*md;rhs2=rhs2+.5*(vk*md+v*nd);
                    loca=loca-2.*t*u*va*Q+r*(nda*G+md*g*na);
                    loc2=loc2-2.*t*((sq(v)+u*vk)*Q+u*v*Qd)
                            +r*(ndk*G+2.*nd*g*n+md*g*(B*sq(n)+nk));
                }
            }else{
                I H=both(r*md,1.-f2);
                I H1=r*nd;
                // constant-drift comparison
                // Use the largest possible drift on [0,r1].
                double cap=(1.+row.r1*I(max(0.,(B*(A-1.+sq(z*(1.-I(0.,sq(I(row.r1)).h))-1.))).h))).h;
                g=both(g,I(0.,cap));
                a.value=a.value+row.weight*H*g;
                a.deriv=a.deriv+row.weight*(H1+H*n)*g;
                if(jet){
                    extra.d2=extra.d2+row.weight*g*(r*ndk+2.*H1*n+H*(sq(n)+nk));
                    extra.da=extra.da+row.weight*g*(r*nda+H*na);
                }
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
                    if((z*(1.-sq(I(row.r1)))).l>=1.){
                        if(!j)a.idg.l=max(a.idg.l,replacement.l);
                        else a.idg.h=min(a.idg.h,replacement.h);
                    }
                    assert(a.idg.valid());
                    a.deriv=both(a.deriv,kr*g1*n1-a.idg);
                    if(jet){
                        extra.ik=extra.ik+wt*g*(sq(n)+nk);
                        extra.ia=extra.ia+wt*g*na;
                        extra.d2=both(extra.d2,kr*g1*(sq(n1)+extra.nk)-extra.ik);
                        extra.da=both(extra.da,kr*g1*extra.na-extra.ia);
                    }
                }
            }
        }
        if(weak){
            I e,e1;
            E=linear(row,row.r0==0?rhs/4.:E,rhs,4.,e);
            E1=linear(row,row.r0==0?rhs1/4.:E1,rhs1,4.,e1);
            local=local+4.*sq(r)*e;local1=local1+4.*sq(r)*e1;
            if(jet){
                I ea,e2;
                Eka=linear(row,row.r0==0?rhsa/4.:Eka,rhsa,4.,ea);
                Ek2=linear(row,row.r0==0?rhs2/4.:Ek2,rhs2,4.,e2);
                partial=partial+row.weight*(loca+4.*t*ea);
                curv=curv+row.weight*(loc2+4.*t*e2);
            }
        }
        if(weak){
            value=value+row.weight*local;
            deriv=deriv+row.weight*local1;
        }else{
            value=branches[0].value+branches[1].value;
            deriv=branches[0].deriv+branches[1].deriv;
        }

    }
    if(jet&&!weak){
        curv=extras[0].d2+extras[1].d2;
        partial=extras[0].da+extras[1].da;
    }
    return {value,deriv,curv,partial};
}
static long long nV,nJ,nF,nG;
static std::FILE* cert;
int verdict(I s,I a,I z,int k,bool all){
    if(grids[k].empty())grids[k]=mesh(64<<k);
    auto q=check<false>(grids[k],s,a,z);
    if(q.value.l>0||q.value.h<0)return 1;
    if(q.deriv.l>0||q.deriv.h<0)return 2;
    if(!all)return 0;
    // For nonnegative profiles beyond 32 require exclusion of double zeros.
    if(s.l>=32.)return 0;
    if(a.l<=.875&&a.h>=.875)return 0;
    q=check<true>(grids[k],s,a,z);
    if(a.h<.875&&q.partial.h<0&&q.curv.h<0)return 3;
    if(a.l>.875&&q.partial.l>0&&q.curv.l>0)return 4;
    return 0;
}
#ifndef RECHECK
void solve(I s,I a,I z,int d){
    double ws0=(s.h-s.l)/max(1.,s.h),wz=z.h-z.l,wa=a.h-a.l;
    double ws=ws0*(a.h>1.1?(s.h<=.5?.045:.28):(s.h<=2?.025:(s.h<=4?.075:.16)));
    double scale=max(.6,z.h);
    wa/=scale;
    if(s.l==0.&&s.h*std::sqrt(z.h)*max(2.,z.h*z.h)>7.5)ws=10.;
    double width=max(ws,max(wz,wa));
    int k=0;
    while(k<5&&width*(64<<k)<.25)k++;
    for(;;){
        int flag=verdict(s,a,z,k,width<.15&&z.h>=.45);
        if(flag){
            if(flag==1)nV++;
            if(flag==2)nJ++;
            if(flag==3)nF++;
            if(flag==4)nG++;
            if(cert)assert(std::fprintf(cert,"%a %a %a %a %a %a %d %d\n",s.l,s.h,a.l,a.h,z.l,z.h,k,flag)>0);
            return;
        }
        if(k>=6||width*(64<<k)>1.35)break;
        ++k;
    }
    if(d>=56){
        printf("unresolved %.12g %.12g %.12g %.12g %.12g %.12g\n",s.l,s.h,a.l,a.h,z.l,z.h);
        exit(2);
    }
    if(ws>wa&&ws>wz){
        double m=(s.l+s.h)*.5;
        solve(I(s.l,m),a,z,d+1);
        solve(I(m,s.h),a,z,d+1);
    }else if(wa>wz){
        double m=(a.l+a.h)*.5;
        solve(s,I(a.l,m),z,d+1);
        solve(s,I(m,a.h),z,d+1);
    }else{
        double m=(z.l+z.h)*.5;
        solve(s,a,I(z.l,m),d+1);
        solve(s,a,I(m,z.h),d+1);
    }
}
int main(int argc,char**argv){
    assert(argc>=7&&std::fegetround()==FE_TONEAREST);
    std::feclearexcept(FE_ALL_EXCEPT);
    if(const char *path=std::getenv("BOX_OUTPUT")){
        cert=std::fopen(path,"a");
        assert(cert);
    }
    I s(atof(argv[1]),atof(argv[2])),a(atof(argv[3]),atof(argv[4])),z(atof(argv[5]),atof(argv[6]));
    if(argc>=8){
        Data q=check<true>(mesh(atoi(argv[7])),s,a,z);
        printf("I % .5g % .5g, J % .5g % .5g, JJ % .5g % .5g, A % .5g % .5g\n",q.value.l,q.value.h,q.deriv.l,q.deriv.h,q.curv.l,q.curv.h,q.partial.l,q.partial.h);
        return 0;
    }
    solve(s,a,z,0);
    if(cert)assert(std::fclose(cert)==0);
    assert(!std::fetestexcept(FE_INVALID|FE_DIVBYZERO|FE_OVERFLOW));
    printf("s [%g,%g] a [%g,%g] z [%g,%g] V %lld J %lld F %lld G %lld CPU %.2f\n",s.l,s.h,a.l,a.h,z.l,z.h,nV,nJ,nF,nG,double(std::clock())/CLOCKS_PER_SEC);
}
#endif
