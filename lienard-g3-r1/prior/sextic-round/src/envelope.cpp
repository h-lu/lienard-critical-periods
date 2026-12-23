#define STRENGTH
#define RECHECK
#include "folds.cpp"
I A;
static int kMax;
void exclude(I s,I z,int d){
    double ws=(s.h-s.l)*.13/max(1.,s.h),wz=(z.h-z.l);
    double width=max(ws,wz);
    int k=0;
    while(k<6&&width*(64<<k)<.5)++k;
    for(;;){
        int flag=verdict(s,A,z,k,false);
        if(flag){
            kMax=max(kMax,k);
            if(flag==1)nV++;
            if(flag==2)nJ++;
            return;
        }
        if(width<.1 && k>=1 && s.l>=1.){
            double r=(s.l+s.h)*.5,v=(z.l+z.h)*.5;
            auto center=check<false>(grids[k],I(r),A,I(v));
            if(center.value.l>0){
                auto q=check<true>(grids[k],s,A,z);
                I ds=(s-r)/s,dz=(z-v)/z;
                I full=hull(I(1.),sq(s)*z);
                I cover=hull(I(1.),sq(I(r))*v)*center.value+full*(ds*q.partial+dz*q.deriv);
                if(cover.l>0){nG++;kMax=max(kMax,k);return;}
            }
        }
        if(k==6||width*(64<<k)>12.)break;
        ++k;
    }
    if(d>=48){
        printf("unresolved %.12g %.12g %.12g %.12g\n",s.l,s.h,z.l,z.h);
        exit(2);
    }
    if(ws>wz){
        double m=(s.l+s.h)*.5;
        exclude(I(s.l,m),z,d+1);
        exclude(I(m,s.h),z,d+1);
    }else{
        double m=(z.l+z.h)*.5;
        exclude(s,I(z.l,m),d+1);
        exclude(s,I(m,z.h),d+1);
    }
}
using Poly=std::vector<I>;
void add(Poly& out,const Poly& a,const Poly& b){
    if(out.size()<a.size()+b.size()-1)out.resize(a.size()+b.size()-1);
    for(size_t i=0;i<a.size();i++)for(size_t j=0;j<b.size();j++)
        out[i+j]=out[i+j]+a[i]*b[j];
}
I norm(const Poly& p){
    I s;
    for(auto x:p){assert(x.valid());s=s+max(x.h,-x.l);}
    return s;
}
I power(I x,int n){I y=1.;while(n-->0)y=y*x;return y;}
// Coefficients in powers of (signed drift * r), polynomial in r^2.
I calc(I z,int m,I C){
    I a=I(1419122.,1419123.)/1000000.;
    Poly p={a-1.+sq(z-1.),-2.*z*(z-1.),sq(z)};
    std::vector<Poly> F(m),A(m),H(m),B(m);
    F[0]=B[0]=Poly{1.};
    I errF,errH,bnorm=1.,fnorm,integral;
    for(int n=1;n<2*m-1;n++){
        Poly ff(2*n+1),hh(2*n+1);
        for(int i=max(1,n-m+1);i<=min(n-1,m-1);++i){
            add(ff,F[i],F[n-i]);add(hh,A[i],B[n-i]);
        }
        if(n<m){
            add(A[n],p,F[n-1]); F[n]=H[n]=B[n]=Poly(2*n+1);
            I moment=1.;
            for(int j=1;j<=n/2;j++)moment=moment*(2*j-1.)/(2.*j);
            I d;
            for(int j=0;j<=2*n;++j){
                A[n][j]=2.*A[n][j]/(n+2.+2.*j);
                F[n][j]=.5*(A[n][j]-ff[j]);
                H[n][j]=A[n][j]+hh[j];
                B[n][j]=H[n][j]/(n+2.*j)-H[n][j];
                d=d+moment*H[n][j];
                moment=moment*(n+2.*j+1.)/(n+2.*j+2.);
            }
            bnorm=bnorm+power(C,n)*norm(B[n]);
            fnorm=fnorm+power(C,n)*norm(F[n]);
            if(n>=4&&!(n%2))integral=integral+(n==4?d:I(0.,power(C,n-4).h)*d);
        }else{
            if(n==m){
                Poly extra;add(extra,p,F[m-1]);
                for(int j=0;j<=2*n;++j)ff[j]=ff[j]-2.*extra[j]/(n+2.+2.*j);
            }
            errF=errF+power(C,n-m)*norm(ff);
            errH=errH+power(C,n-m)*norm(hh);
        }
    }
    // Weighted residual bounds on f, f^2-1 and r g' respectively.
    I boundF=errF/(1.5-fnorm-3.*C/(m+3.));
    I boundA=3.*(norm(F[m-1])+C*boundF)/(m+2.);
    I boundH=4.*(boundA*bnorm+errH)/(1.-I(3.)/m);
    I err=power(C,m-4)*boundH;
    assert(integral.valid() && err.valid());
    return integral-err;
}
int main(){
#ifdef DIRECTED
    assert(std::fesetround(FE_UPWARD)==0);
#else
    assert(std::fegetround()==FE_TONEAREST);
#endif
    std::feclearexcept(FE_ALL_EXCEPT);
    A=I(1419122.,1419123.)/1000000.;
    // Rho <= 1: the divided expansion handles the small central rectangle.
    double smallest=1.;
    for(int i=0;i<256;i++){
        I z(.9375+i*.09375/256.,.9375+(i+1)*.09375/256.);
        assert(z.h<=65.*65./4096.);
        I bound=calc(z,18,65./64.);
        assert(bound.l>1./4096.);
        smallest=min(smallest,bound.l);
    }
    printf("Series 256 boxes, lower bound %a\n",smallest);
    exclude(I(0.,1.), I(.5,.9375),0);
    exclude(I(0.,1.), I(1.03125,2.),0);
    exclude(I(1.,1.5),I(.5,2.),0);
    exclude(I(1.5,4.),I(.5,2.),0);
    exclude(I(4.,32.),I(.5,2.),0);
    printf("V %lld J %lld mean-value %lld max mesh %d\n",nV,nJ,nG,64<<kMax);
    assert(!std::fetestexcept(FE_INVALID|FE_DIVBYZERO|FE_OVERFLOW));
}
