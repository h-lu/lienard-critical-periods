#include "short.hpp"
#include <string>
#include <ctime>
struct Job{double x0,x1,H0,H1,c,nu;};
static const Job cases[]={
 {-4.,-2.,6.1875,48.,6.,1.},
 {-2.,2.,6.1875,10.,3.5,8.},
 {-2.,1.5,10.,13.,3.25,8.},
 {-2.,1.5,13.,48.,4.,4.},
 {1.5,2.,10.,48.,5.5,2.},
 {2.,2.25,6.1875,48.,0.,5.},
 {2.,2.25,6.1875,48.,4.5,2.},
 {2.25,8.,6.1875,48.,0.,9.},
 {2.25,8.,6.1875,48.,8.,1.}
};
int indexcase;
long long calls[12],fits[16],btests;
int maxlvl;
FILE *tree;
bool replay;
I pos(I x){return {max(0.,x.l),max(0.,x.h)};}
I cube(I x){return x*sq(x);}
bool skip(I x,I H){
 if(x.l>=4. && (H-x).h<=8.)return true;
 if((x*(1.-x/H)).l>=4.)return true;
 return false;
}
bool scan(I y,const Data &Q,I lower,I upper,I B,I gap,int depth,bool show){
 ++btests;
 auto [u,v,w]=integral(Q,y);
 if((lower-.5*y*u).l>0.){fits[1]++;return true;}
 if((upper-.5*y*u).h<0.){fits[2]++;return true;}
 if((v-(B+gap)*u).l>0.){fits[3]++;return true;}
 if(depth==0){
   if(show)printf("weight [%g %g] U %g V %g B %g gap %g L %g\n",y.l,y.h,u.l,v.l,B.h,gap.h,lower.l);
   return false;
 }
 double m=.5*(y.l+y.h);
 return scan(I(y.l,m),Q,lower,upper,B,gap,depth-1,show)&&scan(I(m,y.h),Q,lower,upper,B,gap,depth-1,show);
}
bool verify(I x,I H,int k,bool show=false){
 if(skip(x,H))return true;
 const auto &job=cases[indexcase];
 I c=job.c;
 generate(k);Data Q{};
 ++calls[k];
 solve(uniform[k],inv(H),x,c,Q,min(256,32<<k),-1.);
 auto [a,X,B,S]=Q.end[0];auto [y,Y,C,K]=Q.end[1];
 if(c.h==0.){
   I U;
   for(int i=0;i<Q.cnt;i++){
     I v=Q.sums[i].d,t1=2.+v,t2=job.nu+v;
     double w=min((.5*root(2./cube(t1))).l,(.5*root(job.nu/cube(t2))).l);
     U=U+w*Q.head[i];
   }
   if(show)printf("upper entrance X %g, U %g\n",X.h,U.l);
   return U.l>X.h;
 }
 I p=c+sq(c)/H;
 I m=I(max(p.h,inv(y).h)),h=I(min(p.l,inv(y).l));
 if(show)printf("a %g X %g Y %g y %g B %g C %g h %g\n",a.l,X.l,Y.h,y.h,B.h,C.h,h.l);
 if(sq(h).l<=(6./c).h)return false;
 I j2=2.*sq(m)/(sq(h)-4./c),j3=2.*cube(m)/(sq(h)-6./c);
 I L=X*(1.-2./(p*a))+Y*I((1.-j2).l,1.);
 if(L.l<=0.)return false;
 I M=2.*sq(X)/(p*sq(a))+2.*sq(Y)*j3+Y*(C-B)*I((1.-j2).l,1.);
 return scan(I(0.,job.nu),Q,L,X+Y,B,pos(M/L),11,show);
}
int leaves=0,failed=0;
void rec(I x,I H,int depth){
 maxlvl=max(maxlvl,depth);
 int k=0;
 char choice=' ';
 if(replay){
    choice=std::fgetc(tree);
    if(choice>='0'&&choice<='8'){
        k=choice-'0';assert(verify(x,H,k));++leaves;return;
    }
    assert(choice=='x'||choice=='h');
 }else{
    double dx=x.h-x.l,dh=H.h-H.l,sz=max(dx,dh/H.l*2.);
    while(k<7 && sz*(64<<k)<16.)++k;
    if(skip(x,H))k=0;
    for(;;){
      if(verify(x,H,k)){++leaves;std::fputc('0'+k,tree);return;}
      if(k>=8||sz*(64<<k)>25.)break;
      ++k;
    }
    if(depth>=27||sz<.0005){
       verify(x,H,8,true);
       printf("unresolved %.9g:%.9g %.9g:%.9g, leaves %d\n",x.l,x.h,H.l,H.h,leaves);fflush(stdout);exit(3);
    }
    choice=dx>dh/H.l*2.?'x':'h';
    std::fputc(choice,tree);
 }
 if(choice=='x'){
    double q=(x.l+x.h)*.5;
    rec(I(x.l,q),H,depth+1);rec(I(q,x.h),H,depth+1);
 }else{
    double q=(H.l+H.h)*.5;
    rec(x,I(H.l,q),depth+1);rec(x,I(q,H.h),depth+1);
 }
}
void report(double x){
 printf("to %g leaves %d depth %d, calls",x,leaves,maxlvl);for(int i=0;i<=8;++i)printf(" %lld",calls[i]);
 printf(" tests %lld decisions",btests);for(int i=1;i<=11;++i)printf(" %lld",fits[i]);
 printf(" time %.2f\n",double(clock())/CLOCKS_PER_SEC);fflush(stdout);
}
int main(int argc,char**argv){
 init();assert(argc==3);
 replay=std::string(argv[1])=="check";
 assert(replay||std::string(argv[1])=="build");
 tree=std::fopen(argv[2],replay?"rb":"wb");assert(tree);
 for(const auto &j:cases){
    for(double x=j.x0;x<j.x1;x+=.5)rec(I(x,min(j.x1,x+.5)),I(j.H0,j.H1),0);
    if(replay)assert(std::fgetc(tree)=='\n');else std::fputc('\n',tree);
    report(indexcase++);
 }
 if(replay)assert(std::fgetc(tree)==EOF&&std::feof(tree));
 assert(!std::ferror(tree));assert(!std::fclose(tree));finish();
}
