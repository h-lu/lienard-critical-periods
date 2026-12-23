// Negative sign at (a,z)=(1,1), including the divided difference at rho=0.
#define RECHECK
#include "folds.cpp"
int main(){
#ifdef DIRECTED
    assert(std::fesetround(FE_UPWARD)==0);
#else
    assert(std::fegetround()==FE_TONEAREST);
#endif
    std::feclearexcept(FE_ALL_EXCEPT);
    auto rows=mesh(512);
    double upper=-1.;
    for(int i=0;i<256;++i){
        I s(i/64.,(i+1)/64.);
        Data q=check<false>(rows,s,1.,1.);
        assert(q.value.valid()&&q.value.h<-.015625);
        upper=max(upper,q.value.h);
    }
    assert(!std::fetestexcept(FE_INVALID|FE_DIVBYZERO|FE_OVERFLOW));
    std::printf("256 boxes on [0,4], I/C^2 <= %a < -1/64.\n",upper);
}
