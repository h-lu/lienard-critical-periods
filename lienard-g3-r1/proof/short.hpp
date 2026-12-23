// Each root is placed at zero, h=1/H, P(v)=slope*v+h*v^2.
#include "flow.hpp"
struct State {I f=1.,v,h,m,n,l,mb,ms,beta,dbeta;};
struct Bin{ I n,nx,nxx,d;};
struct Boundary{I a,Z,beta,S;};
struct Data {
    std::vector<Bin> sums; Bin jump; std::vector<I> head;
    Boundary end[2];
    int cnt;
    I T;
};
std::vector<Step> uniform[9];
void generate(int i){
    int n=64<<i;
    if(uniform[i].size())return;
    for(int j=0;j<n;j++){
        double a=double(j)/n,b=double(j+1)/n;
        uniform[i].push_back({a,b,I(a,b),b-a,I(b-a)/b});
    }
}
void solve(const std::vector<Step>& rows,I h0,I x,I cut,Data& Q,int bins,double slope){
    // Each enclosure is pointwise on one quadrature cell, times its
    // common width. Multiply by the weight on THAT cell before summing.
    // In particular, signed derivatives are never pooled across cells.
    int i=0,mid=int(rows.size()/2);
    bins=int(rows.size());
    Q.sums.resize(bins);
    Q.head.resize(bins);
    Q.cnt=bins;
    State a[2];
    I T=cut+x,c=root(2.*T);
    Q.T=T;
    I p0=slope*x+h0*sq(x);
    for(int k=0;k<2;++k){
        a[k].mb=-sq(p0);
        a[k].ms=-.5*sq(sq(p0))-3.*(slope+2.*h0*x)*p0;
    }
    for(auto &row:rows){
        auto &sum=Q.sums[i]; ++i;
        I r=row.r,d=T*(1.-sq(r)),w=d-cut;
        w=both(w,x*(1.-sq(r))-cut*sq(r));
        I p=slope*w+h0*sq(w),der=slope+2.*h0*w;
        if(slope==1. && cut.l>=6.){
            I vh=(1.+x*h0)*(1.-sq(r));
            p=both(p,w*vh);
            der=both(der,2.*vh-1.);
        }
        sum.d=d;
        for(int k=0;k<2;++k){
            double sign=k?-1.:1.;I b=sign*c;
            auto &z=a[k];
            I f,v,h;
            z.f=scalar(row,z.f,b*r*p,f);
            I u=inv(f),u2=sq(u),u3=u2*u;
            z.v=linear(row,row.r0==0?der/3.:z.v,der,2.+u2,v);
            z.h=linear(row,row.r0==0?2.*h0/3.:z.h,2.*h0+2.*b*r*sq(v)*u3,2.+u2,h);
            I dm=row.r0==0?b*hull(p/3.,p/(2.+u))*(u+u2):(1.-u2)/r;
            I dn=2.*b*v*u3;
            I dl=2.*b*h*u3-6.*sq(b)*r*sq(v)*sq(u2);
            I m=z.m+row.dr*dm,n=z.n+row.dr*dn,l=z.l+row.dr*dl;
            m.h=min(m.h,7.);assert(m.valid());
            I g=exp_bound(hull(m,z.m)),N=hull(n,z.n),R=hull(l,z.l);
            z.m=m;z.n=n;z.l=l;
            I wt=c*row.dr*g;
            I mb=z.mb+sign*der*wt,ms=z.ms+sign*2.*h0*f*g*wt;
            if(k==0)Q.head[i-1]=Q.head[i-1]+wt;
            sum.n=sum.n+wt;
            if(i<=mid){
                sum.nx=sum.nx+wt*N;
                sum.nxx=sum.nxx+wt*(sq(N)+R);
            }
            if(i>=mid){
                I j=c*r*f,q=inv(j),Z=g/(c*r);
                I bb=both(N-sq(q),hull(z.mb,mb)+(sign*p-q)*Z);
                I ss=hull(z.ms,ms)+(.5*sq(p)-sign*p*q+1.5*sq(q)+sign*j*der)*sq(Z);
                I db=both(R+2.*sq(q)*q*(b*c*sq(r)*v+Z),ss+.5*sq(bb));
                I b0=bb,d0=db;
                if(i>mid){
                    I step=2.*sq(q)*q*wt,ne=z.beta+step;
                    bb=both(bb,hull(z.beta,ne));
                    I de=z.dbeta+step*(bb-3.*q*Z);
                    db=both(db,hull(z.dbeta,de));
                    b0=both(bb,ne);d0=both(db,de);
                    sum.nx=sum.nx+wt*bb;
                    sum.nxx=sum.nxx+wt*(sq(bb)+db);
                }
                if(i==mid||i==int(rows.size())){
                    I j1=c*row.r1*z.f,Z1=exp_bound(z.m)/(c*row.r1),q1=inv(j1);
                    b0=both(b0,z.n-sq(q1));
                    d0=both(d0,z.l+2.*sq(q1)*q1*(b*c*sq(I(row.r1))*z.v+Z1));
                    if(i==mid){
                        Q.jump.d=.75*T;
                        Q.jump.nx=Q.jump.nx+Z1;
                        Q.jump.nxx=Q.jump.nxx+Z1*(z.n+b0);
                    }else Q.end[k]={j1,Z1,b0,both(d0-.5*sq(b0),ss)};
                }
                z.beta=b0;z.dbeta=d0;
            }
            z.mb=mb;z.ms=ms;
        }
    }
}
struct Jet {I a,b,c;};
Jet integral(const Data& Q,I y){
    I m,m1,m2;
    for(int k=0;k<Q.cnt;k++){
        auto &q=Q.sums[k];
        I d=inv(1.+y*q.d),w=d*root(d),R=I((y.l/(1.+y.l*q.d)).l,(y.h/(1.+y.h*q.d)).h);
        m=m+q.n*w;
        if(k<Q.cnt/2){
            m1=m1+w*(q.nx-1.5*R*q.n);
            m2=m2+w*(q.nxx-3.*R*q.nx+3.75*sq(R)*q.n);
        }else{
            m1=m1+w*q.nx;
            m2=m2+w*q.nxx;
        }
    }
    auto &q=Q.jump;
    I d=inv(1.+y*q.d),w=d*root(d);
    m1=m1+w*q.nx;m2=m2+w*(q.nxx-1.5*y*d*q.nx);
    return {m,m1,m2};
}

