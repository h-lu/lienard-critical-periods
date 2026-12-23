// Numerical part of the verifier. The partition is checked separately.
#define REPLAY
#include "sextic.cpp"
int main(){
    static_assert(std::numeric_limits<double>::digits==53);
#ifdef DIRECTED
    assert(std::fesetround(FE_UPWARD)==0);
    assert(plus_hi(1.,0x1p-54)==up(1.));
    assert(plus_hi(-1.,-0x1p-54)==-1.);
    assert(times_hi(0x1p-1022,0x1p-53)==std::numeric_limits<double>::denorm_min());
    assert(times_hi(-0x1p-1022,0x1p-53)==0.);
#else
    assert(std::fegetround()==FE_TONEAREST);
#endif
    std::feclearexcept(FE_ALL_EXCEPT);
    int side,k,count=0,method[3]={};
    char kind;
    I C,b,h;
    for(;;){
        int n=std::scanf(" %d %la %la %la %la %la %la %d %c",
                    &side,&C.l,&C.h,&b.l,&b.h,&h.l,&h.h,&k,&kind);
        if(n==EOF)break;
        assert(n==9 && (kind=='V'||kind=='D'||kind=='C'));
        assert((side==1||side==2)&&k>=0&&k<=6);
        assert(C.l>=0&&C.h<=65536.&&b.l>=0&&b.h<=4.&&h.l>=-1.&&h.h<=1.25);
        if(grids[k].empty())grids[k]=mesh(64<<k);
        auto v=bound(grids[k],C,b,h,side);
        if(v.cut)method[2]++;
        else if(v.value.l>0||v.value.h<0)method[0]++;
        else if(side==1?v.deriv.l>0:v.deriv.h<0)method[1]++;
        else{std::fprintf(stderr,"Unresolved leaf %d\n",count+1);return 2;}
        count++;
    }
    assert(std::feof(stdin)&&!std::ferror(stdin));
    assert(!std::fetestexcept(FE_INVALID|FE_DIVBYZERO|FE_OVERFLOW));
#ifdef LEFT_CHART
    assert(count==48818);
#elif defined(RIGHT_CHART)
    assert(count==73719);
#else
    assert(count==231491);
#endif
    std::printf("All %d boxes verified, value %d slope %d cut %d.\n",
                count,method[0],method[1],method[2]);
}
