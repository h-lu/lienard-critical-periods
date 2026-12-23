// At a putative double zero on the lower branch. The entire tail is tested
// by entrance inequalities, with no differential equation solved there.
#include "short.hpp"
#include <string>
#include <ctime>
long long calls[12],fits[16],btests;
int maxlvl;
FILE *tree;
bool replay,debug;
I pos(I x){return {max(0.,x.l),max(0.,x.h)};}
I cube(I x){return x*sq(x);}
double bfloor(double H){
 if(H<=7.5)return 4.;
 if(H<=10.)return 3.625;
 if(H<=13.)return 3.125;
 if(H<=16.)return 2.5;
 if(H<=18.)return 2.;
 return 1.;
}
bool skip(I x,I H,I b){
 I r=H+x,h=inv(H);
 if(r.h<=0. || (r-3.*b/13.).h<=0. || (2.*r+b-H).h<=0.)return true;
 if(x.h<=0. && (-x*r*h).l>=8.)return true;
 if((.5*(sq(b)-sq(r))+h*(cube(b)+cube(r))/3.).l>=root(pos(3.*(b+r))).h)return true;
 return false;
}
int test(I x,I H,I b,const Data &Q,bool show){
 ++btests;
 auto [u,v,w]=integral(Q,inv(b));
 auto [a,X,B,S]=Q.end[0];auto [y,Y,C,K]=Q.end[1];
 if((Y-X*a/root(sq(a)+2.*b)).h<=0.)return 1;
 if((u-2.*b*(X+Y)).l>=0.)return 2;
 if(Y.l<=0.||u.l<=0.)return 0;
 I p=b+sq(b)/H,area=.5*sq(b)+cube(b)/(3.*H);
 I fmin=I(max(min(y.l,inv(p).l),(y-area).l));
 I m=inv(fmin);

 I P=I(0.,1.); // upper entrance
 I A=2.*b*X,ex=2.*X/a;
 I N=u-A*P;
 I M=N/(2.*b*Y);
 double lower=max(0.,max((1.-2.*b*sq(m)).l,M.l)),upper=min(1.,M.h);
 if(lower>=upper && (lower>upper||lower>=1.||upper<=0.))return 3;
 M=I(lower,upper);
 N=both(N,2.*b*Y*M);
 I D=B-C;
 I N1=v-C*u-A*(D*P+ex*P);
 I g=N1/(2.*b*sq(Y));
 I mass=1.-M;
 I upg=2.*mass*m;
 if(g.h<=0. || g.l>upg.h)return 4;
 I lowg=root(2./b)*root(M)*root(root(root(M)))*mass*root(pos(mass));
 if(g.h<lowg.l)return 5;
 g=I(max(g.l,lowg.l),min(g.h,upg.h));
 if(g.l>g.h)return 6;
 // dM/db >= -M/b - 15 X/(2 b Y).  Use R_y=M_y at the contact.
 I db=.5*y*g-M-7.5*X/Y;
 double center=(C.l+C.h)*.5;
 I L=I(center),T=S+1.5*sq(B-L)-K;
 I curvature=w-3.*L*v+(1.5*sq(L)-K)*u
           -A*(T*P+3.*(B-L)*ex*P+8.*sq(ex)*I(-1.,1.));
 I G=both(N1,2.*b*sq(Y)*g)+(C-L)*N;
 I jc=curvature*N-1.5*sq(G);
 if(jc.l>0.&&db.l>0.)return 7;
 if(show)printf("undecided b [%g %g], X %g Y %g M [%g %g] g [%g %g] db %g S %g, y %g, H %g x %g\n",b.l,b.h,X.h,Y.l,M.l,M.h,g.l,g.h,db.l,jc.l/sq(N).h,y.l,H.l,x.l);
 return 0;
}
bool scan(I x,I H,I b,const Data &Q,int level,bool show){
 if(skip(x,H,b))return true;
 int i=test(x,H,b,Q,show&&level==0);
 if(i){fits[i]++;return true;}
 if(level<=0)return false;
 double q=(b.l+b.h)*.5;
 return scan(x,H,I(b.l,q),Q,level-1,show)&&scan(x,H,I(q,b.h),Q,level-1,show);
}
I brange(I H){
 return {max(bfloor(H.h),(H/9.).l),(.5*H+13./H).h};
}
bool verify(I x,I H,int k,bool show=false){
 I b=brange(H),r=x+H;
 if(skip(x,H,b))return true;
 if(r.l<=0.)return false;
 generate(k);
 Data Q{};
 ++calls[k];
 solve(uniform[k],inv(H),x,H,Q,min(128,32<<k),1.);
 return scan(x,H,b,Q,7,show);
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
    if(skip(x,H,brange(H)))k=0;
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
 printf(" tests %lld decisions",btests);for(int i=1;i<=7;++i)printf(" %lld",fits[i]);
 printf(" time %.2f\n",double(clock())/CLOCKS_PER_SEC);fflush(stdout);
}
int main(int argc,char**argv){
 init();assert(argc==3);
 replay=std::string(argv[1])=="check";
 assert(replay||std::string(argv[1])=="build");
 tree=std::fopen(argv[2],replay?"rb":"wb");assert(tree);
 double l=-38.,u=3.;
 double m=6.1875,M=48.;
 for(double x=l;x<u;x+=.5){
    rec(I(x,min(u,x+.5)),I(m,M),0);
    if(replay)assert(std::fgetc(tree)=='\n');else std::fputc('\n',tree);
    report(x+.5);
 }
 if(replay)assert(std::fgetc(tree)==EOF&&std::feof(tree));
 assert(!std::ferror(tree));assert(!std::fclose(tree));finish();
}
