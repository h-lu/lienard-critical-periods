// P(v)=v^2-A, tip x, moving axis -B. The first pass is independent of B.
#include "flow.hpp"
struct State {I f=1.,v,h,m,n,l,mb,ms,beta,dbeta,alpha,resp;};
struct Bin{ I n,nx,nxx,d,H,Hx,Hxx,ax,axx,ra;};
struct Boundary{I a,Z,u,beta,dbeta,ja,za;};
struct Data {
    std::vector<Bin> sums; Bin jump;
    Boundary end[2];
    int cnt;
    I T,Wa,Wb,Wc,Ch,Za,Zb,Zc,Zp,Wp;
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
void solve(const std::vector<Step>& rows,I A,I x,double cut,Data& Q,int bins){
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
    I p0=sq(x)-A;
    for(int k=0;k<2;++k){
        a[k].mb=-sq(p0);
        a[k].ms=-.5*sq(sq(p0))-6.*x*p0;
    }
    for(auto &row:rows){
        auto &sum=Q.sums[i]; ++i;
        I r=row.r,d=T*(1.-sq(r)),w=d-cut;
        w=both(w,x*(1.-sq(r))-cut*sq(r));
        I p=sq(w)-A;
        sum.d=d;
        for(int k=0;k<2;++k){
            double sign=k?-1.:1.;I b=sign*c;
            auto &z=a[k];
            I f,v,h,al;
            z.f=scalar(row,z.f,b*r*p,f);
            I u=inv(f),u2=sq(u),u3=u2*u;
            z.v=linear(row,row.r0==0?2.*w/3.:z.v,2.*w,2.+u2,v);
            z.h=linear(row,row.r0==0?I(2.)/3.:z.h,2.+2.*b*r*sq(v)*u3,2.+u2,h);
            z.alpha=linear(row,row.r0==0?-inv(I(3.)):z.alpha,-1.,2.+u2,al);
            I resp=z.resp+2.*b*al*u3*row.dr;
            I dm=row.r0==0?b*hull(p/3.,p/(2.+u))*(u+u2):(1.-u2)/r;
            I dn=2.*b*v*u3;
            I dl=2.*b*h*u3-6.*sq(b)*r*sq(v)*sq(u2);
            I m=z.m+row.dr*dm,n=z.n+row.dr*dn,l=z.l+row.dr*dl;
            m.h=min(m.h,6.);assert(m.valid());
            I g=exp_bound(hull(m,z.m)),N=hull(n,z.n),R=hull(l,z.l);
            z.m=m;z.n=n;z.l=l;
            I wt=c*row.dr*g;
            I mb=z.mb+sign*2.*w*wt,ms=z.ms+sign*2.*f*g*wt;
            sum.n=sum.n+wt;
            sum.ra=sum.ra+wt*hull(z.resp,resp);
            z.resp=resp;
            if(i<=mid){
                sum.nx=sum.nx+wt*N;
                sum.nxx=sum.nxx+wt*(sq(N)+R);
            }
            if(i>=mid){
                I j=c*r*f,q=inv(j),Z=g/(c*r);
                I bb=both(N-sq(q),hull(z.mb,mb)+(sign*p-q)*Z);
                I ss=hull(z.ms,ms)+(.5*sq(p)-sign*p*q+1.5*sq(q)+sign*2.*j*w)*sq(Z);
                I db=both(R+2.*sq(q)*q*(b*c*sq(r)*v+Z),ss+.5*sq(bb));
                I b0=bb,d0=db;
                if(i>mid){
                    I step=2.*sq(q)*q*wt,ne=z.beta+step;
                    bb=both(bb,hull(z.beta,ne));
                    I de=z.dbeta+step*(bb-3.*q*Z);
                    db=both(db,hull(z.dbeta,de));
                    b0=both(bb,ne);d0=both(db,de);
                    I H=wt*sq(q),R1=H*(bb-2.*Z*q),R2=H*(sq(bb)+db-6.*Z*q*bb+6.*sq(Z*q));
                    sum.H=sum.H+H;sum.Hx=sum.Hx+R1;sum.Hxx=sum.Hxx+R2;
                    sum.ax=sum.ax+hull(0.,R1);sum.axx=sum.axx+hull(0.,R2);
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
                    }else Q.end[k]={j1,Z1,z.n,b0,d0,b*c*z.alpha,resp};
                }
                z.beta=b0;z.dbeta=d0;
            }
            z.mb=mb;z.ms=ms;
        }
    }
}
// Uniform estimates on the half-line to the left of the cut. y=1/(B-cut).
bool tails(I A,double cut,Data &Q){
    I P=sq(I(cut))-A;
    auto &X=Q.end[0],&Y=Q.end[1];
    if((P*Y.a).h>1.296875||((sq(I(cut))+6.)*Y.a).l<1.)return false;
    I loss;
    for(int k=0;k<2;++k){
        auto &e=Q.end[k];
        I J2,J3,J4;
        if(!k){
            I q=inv(e.a);
            J2=2.*q/P;J3=sq(q)/P;J4=2.*q*sq(q)/(3.*P);
        }else{
            I h=sq(P/(I(13.)/10.)),q=sq(I(cut))+6.;
            J2=2.*sq(q)/(h-4./I(cut));
            J3=2.*sq(q)*q/(h-6./I(cut));
            J4=2.*sq(sq(q))/(h-8./I(cut));
        }
        // C bounds the logarithmic derivative of the tail transport.
        I C=2.*J3,E=C*C+6.*J4;
        I R=-I(0.,J2.h);
        I K=k?(mag(e.ja)+sq((I(13.)/10.)/P))*J3:mag(e.ja)*J3+J2/P;
        I Ra=pm((2.*K*(1.+J2)).h);
        if(k==1){
            // Differentiating the forcing also changes log r at fixed entry.
            // Its derivative uses an UNweighted-in-r time integral.
            I h=sq(P/(I(13.)/10.)),q=sq(I(cut))+6.;
            Ra=pm((2.*K+8.*(mag(e.ja)+inv(h))*sq(sq(q))*q/sq(h-10./I(cut))).h);
        }else if(J2.h<1.)Ra.h=0.;
        Q.Zp=Q.Zp+e.Z*e.za;
        Q.Wp=Q.Wp+e.Z*(R*e.za+Ra);
        Q.Za=Q.Za+e.Z;
        Q.Zb=Q.Zb+e.Z*e.beta;
        Q.Zc=Q.Zc+e.Z*(sq(e.beta)+e.dbeta);
        I R1=I(-1.,0.)*C*J2+I(0.,C.h);
        I R2=pm(((sq(C)+E)*J2+6.*C*J3+6.*J4).h);
        Q.Wa=Q.Wa+e.Z*R;
        Q.Wb=Q.Wb+e.Z*(R*e.beta+e.Z*R1);
        Q.Wc=Q.Wc+e.Z*(R*(sq(e.beta)+e.dbeta)+3.*e.Z*R1*e.beta+sq(e.Z)*R2);
        loss=loss+e.Z*(J2+Q.T/sq(e.a));
    }
    Q.Ch=loss/(X.Z+Y.Z);
    // Integrate the constant jet of the cut separately from the last 3/4 of the segment.
    I a,b,c;
    for(int k=Q.cnt-1;k>=Q.cnt/2;--k){
        auto &q=Q.sums[k];
        // A pointwise enclosure of (dt/dr) * cell_width, not its average.
        I volume=Q.T*I(double(2*k)/(Q.cnt*Q.cnt),double(2*k+2)/(Q.cnt*Q.cnt));
        q.n=q.n-volume*Q.Za;q.n.l=max(0.,q.n.l);
        q.ra=q.ra-volume*Q.Zp;
        q.nx=q.nx-volume*Q.Zb;
        q.nxx=q.nxx-volume*Q.Zc;
        q.n=both(q.n,(a+hull(0.,q.H))*volume);
        q.nx=both(q.nx,(b+q.ax)*volume);
        q.nxx=both(q.nxx,(c+q.axx)*volume);
        a=a+q.H;b=b+q.Hx;c=c+q.Hxx;
    }
    return true;
}
struct Jet {I a,b,c,p;};
Jet integral(const Data& Q,I y){
    I m,m1,m2,mp;
    for(int k=0;k<Q.cnt;k++){
        auto &q=Q.sums[k];
        I d=inv(1.+y*q.d),w=d*root(d),R=I((y.l/(1.+y.l*q.d)).l,(y.h/(1.+y.h*q.d)).h);
        m=m+q.n*w;mp=mp+q.ra*w;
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
    return {m,m1,m2,mp};
}
long long flags[3];
bool check(const Data& Q,I y,int dep){
    Jet m=integral(Q,y);
    I d=inv(root(1.+y*Q.jump.d)),W=Q.Wa+d*Q.Za;
    I V=W-.5*y*m.a,D=Q.Wb+d*Q.Zb-.5*y*m.b,H=Q.Wc+d*Q.Zc-.5*y*m.c;
    if(nz(V)){flags[0]++;return true;}
    if(nz(D)){flags[1]++;return true;}
    I A1=Q.Wp+d*Q.Zp-.5*y*m.p;
    if(A1.h<0&&H.l>0&&(Q.Ch*root(1.+y*Q.T)).h<1.){flags[2]++;return true;}
    if(dep>=18||y.h-y.l<1.e-9)return false;
    I hit=both(y,2.*W/m.a);
    if(dep>2&&(hit.h-hit.l)>.74*(y.h-y.l) && hit.h-hit.l<.055*hit.h)return false;
    double mid=.5*(hit.l+hit.h);
    return check(Q,I(hit.l,mid),dep+1)&&check(Q,I(mid,hit.h),dep+1);
}
bool certify(I A,I x,double cut,I B,int k){
    generate(k);
    Data Q{};
    solve(uniform[k],A,x,cut,Q,min(512,32<<k));
    if(!tails(A,cut,Q))return false;
    I y(B.h>0?inv(I(B.h)-cut).l:0.,inv(I(B.l)-cut).h);
    return check(Q,y,0);
}
static int active[10],deepest,largest;
static bool replay;
static FILE *tree;
void rec(I A,I x,double cut,I B,int dep){
    double lenA=(A.h-A.l)*.53,lenX=x.h-x.l,h=max(lenA,lenX);
    if(replay){
        int op=std::fgetc(tree);
        if(op=='x'){
            double mid=(x.l+x.h)*.5;assert(x.l<mid&&mid<x.h);
            rec(A,I(x.l,mid),cut,B,dep+1);rec(A,I(mid,x.h),cut,B,dep+1);
        }else if(op=='a'){
            double mid=(A.l+A.h)*.5;assert(A.l<mid&&mid<A.h);
            rec(I(A.l,mid),x,cut,B,dep+1);rec(I(mid,A.h),x,cut,B,dep+1);
        }else{
            int k=op-'0';assert(k>=0&&k<=7);
            assert(certify(A,x,cut,B,k));
            largest=max(largest,k);deepest=max(deepest,dep);
            active[k]++;
        }
        return;
    }
    int k=0;
    while(k<4 && (64<<k)*h<.65)++k;
    for(;;){
        if(certify(A,x,cut,B,k)){
            largest=max(largest,k);deepest=max(deepest,dep);
            std::fputc('0'+k,tree);
            active[k]++;return;
        }
        if(k==7||h*(64<<k)>6.)break;
        ++k;
    }
    if(dep>=36){
        printf("Unresolved %a %a %a %a\n",A.l,A.h,x.l,x.h);exit(2);
    }
    if(lenA>lenX){
        std::fputc('a',tree);
        double mid=.5*(A.h+A.l);
        rec(I(A.l,mid),x,cut,B,dep+1);rec(I(mid,A.h),x,cut,B,dep+1);
    }else{
        std::fputc('x',tree);
        double mid=.5*(x.h+x.l);
        rec(A,I(x.l,mid),cut,B,dep+1);rec(A,I(mid,x.h),cut,B,dep+1);
    }
}
// A, x, cut, B. Zero upper endpoint of B denotes +infinity.
struct Region {I A,x;double cut;I B;};
const Region regions[]={
    {{0.,1.},{-2.5,4.},3.,{3.46875,0.}},
    {{1.,1.75},{-2.5,4.},3.25,{3.46875,0.}},
    {{1.75,2.},{-2.5,4.},3.375,{3.46875,0.}},
    {{2.,2.25},{-2.5,2.5},3.4375,{3.46875,8.}},
    {{2.,2.25},{2.5,4.},3.4375,{3.46875,8.}},
    {{2.,2.25},{-2.5,4.},5.,{8.,0.}}
};
#include <string>
int main(int argc,char**argv){
    if(argc!=3 || (std::string(argv[1])!="build" && std::string(argv[1])!="check")){
        std::fprintf(stderr,"Usage: axis build|check FILE\n");return 2;
    }
    replay=std::string(argv[1])=="check";
    tree=std::fopen(argv[2],replay?"rb":"wb");assert(tree);
    init();
    int id=0;
    for(const auto &r:regions){
        for(int &a:active)a=0;
        deepest=largest=0;
        for(auto &f:flags)f=0;
        rec(r.A,r.x,r.cut,r.B,0);
        if(replay)assert(std::fgetc(tree)=='\n');
        else std::fputc('\n',tree);
        printf("%d depth %d mesh %d leaves:",++id,deepest,64<<largest);
        for(int i=0;i<=largest;i++)printf(" %d",active[i]);
        if(replay)printf(" accepted y intervals: %lld %lld %lld",flags[0],flags[1],flags[2]);
        printf("\n");std::fflush(stdout);
    }
    assert(!std::ferror(tree));
    if(replay)assert(std::fgetc(tree)==EOF&&std::feof(tree));
    assert(!std::fclose(tree));
    finish();
    puts("Verified all six regions.");
}
