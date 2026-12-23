#define SECTION_LIBRARY
#include "section.cpp"
#include <string>
constexpr double Hmin=48.;
int verify(I h,I x,int id,int k,bool show=false){
    generate(k);
    Data Q{};
    solve(uniform[k],h,x,id==1?3.:(id==3?10.:12.),Q,min(512,32<<k),id==3?-1.:1.);
    auto &X=Q.end[0],&Y=Q.end[1];
    if(id==3){
        if(X.Z.l<0x1p-64||X.Z.h>8.||Y.Z.h>0x1p-96||X.a.l<38.||Y.a.h>.125||
           Y.a.l<.0625||mag(Y.beta)>256.||mag(X.beta)>256.)return 0;
        for(int k=0;k<96;k++){
            I y(k/64.,(k+1)/64.);
            auto [U,V,W]=integral(Q,y);
            if((.98*X.Z-.5*y*U).l>0.)continue;
            if((V-(X.beta+.015625)*U).l>0.)continue;
            if(show)printf("L: X %g,%g Y %g f %g a %g b %g V/U %g nu %g\n",X.Z.l,X.Z.h,Y.Z.h,Y.a.h,X.a.l,X.beta.h,(V/U).l,y.l);
            return 0;
        }
        return 1;
    }
    auto part=[&](I nu)->int{
    auto [U,V,W]=integral(Q,nu);
    if(U.l<=.5||U.h>=100.||mag(V)>4096.)return 0;
    if(id==1){
        I gap=W/U-1.5*sq(V/U)-Y.S;
        return gap.l>.0625 ? 1:0;
    }
    if(X.Z.h>0x1p-96 || X.a.h>0.1875 || X.a.l<0.0625 ||
       mag(X.beta)>128.||mag(Y.beta)>128.||mag(X.S)>8192.||mag(Y.S)>8192.)return 0;
    if(id==0){
        return (U-32.*Y.Z).h<0. && Y.Z.l>.75 && Y.Z.h<12. && (V-Y.beta*U-2.125*sq(Y.Z)).h<0.?1:0;
    }
    if(Y.Z.h>6.)return 0;
    I B=X.beta,C=Y.beta,Z=Y.Z,S=X.S;
    I diff=B-C;
    // Use one-sided comparisons when the two logarithmic derivatives separate.
    if(diff.h<-.015625 && (V-(B+0x1p-10)*U+(-diff-0x1p-10)*Z*(Hmin/2.)).l>.125) return 2;
    if(diff.l>.125 && (V-(B-0x1p-10)*U-(diff-.0625)*Z*(Hmin/2.)).h<-.125) return 3;
    // Otherwise use the Schwarzian at the contact, keeping the long interval symbolic.
    I residual=W-3.*C*V+(1.5*sq(C)-S+0x1p-10)*U;
    if(Y.Z.h<2.25 && (S-Y.S).l>1.375 && (residual-Z*(Hmin/8.)).h<-.125) return 4;
    if(show)printf("Y = %g,%g gap %g residual %g\n",Z.l,Z.h,(S-Y.S).l,residual.h);
    return 0;
    };
    if(id==2)return part(I(0.,1./32.));
    for(int j=0;j<8;++j)
        if(!part(I(j/256.,(j+1)/256.)))return 0;
    return 1;
}
static FILE *file;
static bool replay;
static int cnt[9],decision[5],deep;
void rec(I h,I x,int id,int depth){
    int k=0;
    if(replay){
        int p=std::fgetc(file);
        if(p=='h'){
            double a=(h.l+h.h)*.5;assert(h.l<a&&a<h.h);
            rec(I(h.l,a),x,id,depth+1);rec(I(a,h.h),x,id,depth+1);return;
        }
        if(p!='x'){
            k=p-'0';assert(k>=0&&k<=8);
            int w=verify(h,x,id,k);assert(w);
            decision[w]++;cnt[k]++;deep=max(deep,depth);return;
        }
    }else{
        double width=max(x.h-x.l,16.*(h.h-h.l));
        while(k<4 && (64<<k)*width<2.)k++;
        for(;;){
            int w=verify(h,x,id,k);
            if(w){
                decision[w]++;cnt[k]++;deep=max(deep,depth);
                std::fputc('0'+k,file);return;
            }
            if(k==8||width*(64<<k)>24.)break;
            ++k;
        }
        if(depth>=20){
            printf("h= %g %g id=%d\n",h.l,h.h,id);verify(h,x,id,k,true);
            printf("NOT VERIFIED %.12g %.12g\n",x.l,x.h);exit(2);
        }
        if(x.h-x.l<16.*(h.h-h.l)){
            double a=(h.l+h.h)*.5;
            std::fputc('h',file);
            rec(I(h.l,a),x,id,depth+1);rec(I(a,h.h),x,id,depth+1);return;
        }
        std::fputc('x',file);
    }
    double mid=(x.l+x.h)*.5;
    assert(x.l<mid&&mid<x.h);
    rec(h,I(x.l,mid),id,depth+1);
    rec(h,I(mid,x.h),id,depth+1);
}
int main(int argc,char**argv){
    if(argc!=3 || (std::string(argv[1])!="build" && std::string(argv[1])!="check")){
        std::fprintf(stderr,"Usage: intermediate build|check FILE\n");return 2;
    }
    replay=std::string(argv[1])=="check";
    file=std::fopen(argv[2],replay?"rb":"wb");assert(file);
    init();
    const I ranges[]={{-10.5,-1.},{-1.,4.},{-4.5,4.},{-4.,4.5}};
    for(int id=0;id<4;id++){
        deep=0;
        for(int &v:cnt)v=0;
        for(int &v:decision)v=0;
        rec(I(.0078125,0.02099609375),ranges[id],id,0);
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


