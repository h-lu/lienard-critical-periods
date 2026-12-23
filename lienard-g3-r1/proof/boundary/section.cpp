// Each root is placed at zero, h=1/H, P(v)=slope*v+h*v^2.
#include "flow.hpp"
struct State {I f=1.,v,h,m,n,l,mb,ms,beta,dbeta;};
struct Bin{ I n,nx,nxx,d;};
struct Boundary{I a,Z,beta,S;};
struct Data {
    std::vector<Bin> sums; Bin jump;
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
void solve(const std::vector<Step>& rows,I h0,I x,double cut,Data& Q,int bins,double slope){
    // Each enclosure is pointwise on one quadrature cell, times its
    // common width. Multiply by the weight on THAT cell before summing.
    // In particular, signed derivatives are never pooled across cells.
    int i=0,mid=int(rows.size()/2);
    bins=int(rows.size());
    Q.sums.resize(bins);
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
            m.h=min(m.h,6.);assert(m.valid());
            I g=exp_bound(hull(m,z.m)),N=hull(n,z.n),R=hull(l,z.l);
            z.m=m;z.n=n;z.l=l;
            I wt=c*row.dr*g;
            I mb=z.mb+sign*der*wt,ms=z.ms+sign*2.*h0*f*g*wt;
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

#ifndef SECTION_LIBRARY
#include <string>
constexpr double Hmin=128.;
int verify(I x,int id,int k,bool show=false){
    generate(k);
    Data Q{};
    solve(uniform[k],I(0.,1./Hmin),x,id==1?3.:12.,Q,min(512,32<<k),id==3?-1.:1.);
    auto &X=Q.end[0],&Y=Q.end[1];
    if(id==3){
        if(X.Z.l<0x1p-70||X.Z.h>8.||Y.Z.h>0x1p-96||X.a.l<60.||Y.a.h>.125||
           Y.a.l<.0625||mag(Y.beta)>256.||mag(X.beta)>256.)return 0;
        auto [U,V,W]=integral(Q,I(0.,inv(I(16.)).h));
        if((.98*X.Z-U/32.).l>0.)return 1;
        if((V-(X.beta+.015625)*U).l>0.)return 2;
        if(show)printf("L: X %g,%g Y %g f %g a %g b %g V/U %g\n",X.Z.l,X.Z.h,Y.Z.h,Y.a.h,X.a.l,X.beta.h,(V/U).l);
        return 0;
    }
    auto [U,V,W]=integral(Q,I(0.,2./Hmin));
    if(U.l<=1.||U.h>=100.)return 0;
    if(id==1){
        I gap=W/U-1.5*sq(V/U)-Y.S;
        return gap.l>.0625 ? 1:0;
    }
    if(X.Z.h>0x1p-96 || X.a.h>0.125 || X.a.l<0.0625 ||
       mag(X.beta)>128.||mag(Y.beta)>128.||mag(X.S)>8192.||mag(Y.S)>8192.)return 0;
    if(id==0){
        return (U-32.*Y.Z).h<0. && Y.Z.l>.75 && Y.Z.h<12. && (V-Y.beta*U-3.*sq(Y.Z)).h<0.?1:0;
    }
    if(Y.Z.h>6.)return 0;
    I B=X.beta,C=Y.beta,Z=Y.Z,S=X.S;
    I diff=B-C;
    // Use one-sided comparisons when the two logarithmic derivatives separate.
    if(diff.h<-.015625 && (V-(B+0x1p-10)*U+(-diff-0x1p-10)*Z*(Hmin/2.)).l>.125) return 2;
    if(diff.l>.015625 && (V-(B-0x1p-10)*U-(diff-0x1p-8)*Z*(Hmin/2.)).h<-.125) return 3;
    // Otherwise use the Schwarzian at the contact, keeping the long interval symbolic.
    I residual=W-3.*C*V+(1.5*sq(C)-S+0x1p-10)*U;
    if(Y.Z.h<2.0 && (S-Y.S).l>.75 && (residual-Z*(Hmin/8.)).h<-.125) return 4;
    if(show)printf("Y = %g,%g gap %g residual %g\n",Z.l,Z.h,(S-Y.S).l,residual.h);
    return 0;
}
static FILE *file;
static bool replay;
static int cnt[9],decision[5],deep;
void rec(I x,int id,int depth){
    int k=0;
    if(replay){
        int p=std::fgetc(file);
        if(p!='x'){
            k=p-'0';assert(k>=0&&k<=8);
            int w=verify(x,id,k);assert(w);
            decision[w]++;cnt[k]++;deep=max(deep,depth);return;
        }
    }else{
        double width=x.h-x.l;
        while(k<4 && (64<<k)*width<2.)k++;
        for(;;){
            int w=verify(x,id,k);
            if(w){
                decision[w]++;cnt[k]++;deep=max(deep,depth);
                std::fputc('0'+k,file);return;
            }
            if(k==8||width*(64<<k)>24.)break;
            ++k;
        }
        if(depth>=22){
            verify(x,id,k,true);
            printf("NOT VERIFIED %.12g %.12g\n",x.l,x.h);exit(2);
        }
        std::fputc('x',file);
    }
    double mid=(x.l+x.h)*.5;
    assert(x.l<mid&&mid<x.h);
    rec(I(x.l,mid),id,depth+1);
    rec(I(mid,x.h),id,depth+1);
}
int main(int argc,char**argv){
    if(argc!=3 || (std::string(argv[1])!="build" && std::string(argv[1])!="check")){
        std::fprintf(stderr,"Usage: section build|check FILE\n");return 2;
    }
    replay=std::string(argv[1])=="check";
    file=std::fopen(argv[2],replay?"rb":"wb");assert(file);
    init();
    const I ranges[]={{-9.,-1.},{-1.,4.},{-4.25,4.},{-4.,4.25}};
    for(int id=0;id<4;id++){
        deep=0;
        for(int &v:cnt)v=0;
        for(int &v:decision)v=0;
        rec(ranges[id],id,0);
        if(replay)assert(std::fgetc(file)=='\n');
        else std::fputc('\n',file);
        printf("Range %d depth %d leaves:",id,deep);
        for(int i:cnt)printf(" %d",i);
        printf(" decisions:");
        for(int i=1;i<=4;i++)printf(" %d",decision[i]);
        puts("");std::fflush(stdout);
    }
    assert(!std::ferror(file));
    if(replay)assert(std::fgetc(file)==EOF&&std::feof(file));
    assert(!std::fclose(file));finish();
    puts("All four section inequalities verified.");
}


#endif
