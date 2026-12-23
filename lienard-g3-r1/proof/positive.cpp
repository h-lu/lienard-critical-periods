// Upper-branch contacts, right-root coordinates. See the manuscript supplementary proof.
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
 if(r.h<=4. || (r+b*.5-H*.25).h<=0.)return true;
 if(x.h<=0. && (-x*r*h).l>=4.)return true;
 return false;
}
int far(I x,I H,const Data &Q,bool show){
 auto [a,X,B,S]=Q.end[0];auto [y,Y,C,K]=Q.end[1];
 I b=20.*(1.+Q.T);
 if(a.l<=.5||y.l<=.5||b.l<79.)return 0;
 I ib=I(0.,inv(b).h);
 auto [u,v,w]=integral(Q,ib);
 I coeff=16.*X/a,loss=640.*sq(X/a),e=1.e-10;
 I j0(0.,(18.*(1.+Q.T)).h),j1(0.,1.e12);
 for(int i=4;i<=11;++i){
   I t=root(y)*(i/8.),p=t+sq(t)/H,area=.5*sq(t)+cube(t)/(3.*H);
   if((y-area).l<=0.||t.h>=.375*b.l)continue;
   I k=inv(root(1.-t/b));
   j0.l=max(j0.l,(t*(1.-t/(y*(y-area)))).l);
   j0.h=min(j0.h,(cube(k)*(t+y/p)).h);
   j1.h=min(j1.h,(cube(k)*(sq(t)/cube(y-area)+inv(p))).h);
 }
 I z0=Y*j0;I delta=B-C;
 if((.125*X-.5*ib*(u+z0+e)).l>0.)return 11;
 if((v-(B+coeff)*u+(-delta-coeff)*z0).l>e.h)return 1;
 if((v-B*u-delta*z0+sq(Y)*j1).h< -e.h)return 2;
 I Sv=S-loss;
 I g=w-3.*C*v+(1.5*sq(C)-Sv)*u+(K-Sv)*z0;
 if(g.h< -e.h)return 3;
 if(show)printf("Far failure H %g, x %g, X %g Y %g a %g U %g V %g B %g C %g j0 %g %g j1 %g diff %g\n",H.l,x.l,X.h,Y.h,a.l,u.l,v.l,B.l,C.l,j0.l,j0.h,j1.h,g.h);
 return 0;
}
int test(I x,I H,I b,const Data &Q,bool show){
 ++btests;
 auto [a,X,B,S]=Q.end[0];auto [y,Y,C,K]=Q.end[1];
 auto [u,v,w]=integral(Q,inv(b));
 if((2.*b*(X+Y)-u).h<0.)return 4;
 I p=b+sq(b)/H,area=.5*sq(b)+cube(b)/(3.*H);
 I loss=sq(pos(area-y))/b,tail=exp_bound(-loss);
 if((2.*b*(X+Y*tail)-u).h<0.)return 5;
 I U;
 for(int i=0;i<Q.cnt;++i){
    I t=inv(root(1.+Q.sums[i].d/b));U=U+Q.head[i]*cube(t);
 }
 if((2.*b*X-U).h<0.)return 6;
 I M(max(p.l,inv(y).l),max(p.h,inv(y).h));
 I c=2.*root(y)+2.;M.h=min(M.h,(inv(y)+c+sq(c)/H+1.).h);M.l=0.;
 I diff=B-C;
 if((diff-2.*M*Y).l>=0. && (B*u-v-2.*b*Y*diff*tail).l>0.)return 7;
 // Entrance derivative lower bound through the zero equation.
 I A=u/(2.*b),J=2.*b*sq(M);
 if(X.l>0.){
   I low=(A-Y*tail)/X,high=(A+Y*J)/X;
   if(high.h<=0.||low.l>=1.)return 8;
   I R(max(0.,low.l),min(1.,high.h));
   I lower=root(2./b)*root(R)*root(root(root(R)))*(1.-R)*root(pos(1.-R));
   if((diff-2.*M*Y).l>=0. && (B*u-v+2.*b*(sq(X)*lower-Y*diff*tail)).l>0.)return 9;
   I s=2.;
   if(b.l>2.){
    I k=inv(root(1.-s/b));
    I a2=a+sq(s)*.5+cube(s)/(3.*H);
    I z=exp_bound(-s/sq(a));
    I lowerR=1.-k+z*k*(1.-2./((s+sq(s)/H)*a2));
    if(lowerR.l>R.h)return 10;
   }
 }
 if(show)printf("Med failure b [%g %g] H %g x %g X %g a %g Y %g C %g B %g U %g V %g ratio %g p %g tail %g\n",b.l,b.h,H.l,x.l,X.h,a.l,Y.h,C.h,B.l,u.l,v.h,(u/(2.*b)).l,p.h,tail.h);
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
 return {max(bfloor(H.h),(H/9.).l),(20.*(5.+H)).h};
}
bool verify(I x,I H,int k,bool show=false){
 I b=brange(H),r=x+H;
 if(skip(x,H,b))return true;
 if(r.l<3.)return false;
 generate(k);
 Data Q{};
 ++calls[k];
 solve(uniform[k],inv(H),x,H,Q,min(128,32<<k),1.);
 int j=far(x,H,Q,show);
 if(!j)return false;
 ++fits[j];
 
 b.h=(20.*(1.+r)).h;
 return scan(x,H,b,Q,10,show);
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
 printf(" tests %lld decisions",btests);for(int i=1;i<=11;++i)printf(" %lld",fits[i]);
 printf(" time %.2f\n",double(clock())/CLOCKS_PER_SEC);fflush(stdout);
}
int main(int argc,char**argv){
 init();assert(argc==3);
 replay=std::string(argv[1])=="check";
 assert(replay||std::string(argv[1])=="build");
 tree=std::fopen(argv[2],replay?"rb":"wb");assert(tree);
 double l=-8.,u=4.;
 double m=6.1875,M=48.;
 for(double x=l;x<u;x+=.5){
    rec(I(x,min(u,x+.5)),I(m,M),0);
    if(replay)assert(std::fgetc(tree)=='\n');else std::fputc('\n',tree);
    report(x+.5);
 }
 if(replay)assert(std::fgetc(tree)==EOF&&std::feof(tree));
 assert(!std::ferror(tree));assert(!std::fclose(tree));finish();
}
