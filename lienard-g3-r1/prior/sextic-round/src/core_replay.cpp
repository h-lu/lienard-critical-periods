// Numerical part of the verifier. The partition is checked separately.
#define RECHECK
#include "folds.cpp"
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
    int k,tag,counts[5]={};
    I s,a,z;
    for(;;){
        int n=std::scanf(" %la %la %la %la %la %la %d %d",
                    &s.l,&s.h,&a.l,&a.h,&z.l,&z.h,&k,&tag);
        if(n==EOF)break;
        assert(n==8&&k>=0&&k<=6&&tag>=1&&tag<=4);
        assert(s.l>=0&&s.h<=4096.&&a.l>=.328125&&a.h<=1.8125&&z.l>=.03125&&z.h<=4.);
        int result=verdict(s,a,z,k,true);
        if(!result){
            std::fprintf(stderr,"Unresolved leaf %a %a %a %a %a %a %d\n",
                    s.l,s.h,a.l,a.h,z.l,z.h,k);
            return 2;
        }
#ifdef STRENGTH
        assert(a.l==1.&&a.h==1.);
        if(result==4)assert(s.l>=26.5&&s.h<=31.&&z.l>=279./256.&&z.h<=290./256.);
#endif
        ++counts[result];
    }
    assert(std::feof(stdin)&&!std::ferror(stdin)&&counts[1]>0);
    assert(!std::fetestexcept(FE_INVALID|FE_DIVBYZERO|FE_OVERFLOW));
    std::printf("Verified %d boxes, V %d J %d F %d G %d.\n",
            counts[1]+counts[2]+counts[3]+counts[4],
            counts[1],counts[2],counts[3],counts[4]);
}
