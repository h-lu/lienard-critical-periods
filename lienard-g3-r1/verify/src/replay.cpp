// Include only the interval-independent part of the verified solver.
#include "directed.hpp"
#include "transcendentals.inc"
#include "solver.inc"

int main(int argc, char** argv) {
    static_assert(std::numeric_limits<double>::digits==53);
    assert(argc==3);
    assert(std::fesetround(FE_UPWARD)==0);
    assert(plus_hi(1., 0x1p-54)==up(1.));
    assert(plus_hi(-1.,-0x1p-54)==-1.);
    assert(times_hi(0x1p-1022,0x1p-53)==std::numeric_limits<double>::denorm_min());
    assert(times_hi(-0x1p-1022,0x1p-53)==0.);
    std::feclearexcept(FE_ALL_EXCEPT);
    auto input=std::fopen(argv[1],"r");
    leaves=std::fopen(argv[2],"w");
    assert(input && leaves);
    std::vector<Step> grids[7];
    for (int i=0;i<7;++i) grids[i]=mesh(64<<i);
    int side,n,count=0;
    char kind;
    I C,b;
    double skip[4];
    for (;;) {
        int seen=std::fscanf(input," %d %la %la %la %la %d %c %la %la %la %la",
            &side,&C.l,&C.h,&b.l,&b.h,&n,&kind,&skip[0],&skip[1],&skip[2],&skip[3]);
        if (seen==EOF) break;
        assert(seen==11 && (kind=='I'||kind=='D'));
        int i=0;
        while (i<7 && n!=(64<<i)) ++i;
        assert(i<7);
        auto out=bound(grids[i],C,b);
        if (kind=='I') assert(out.value.l>0.||out.value.h<0.);
        if (kind=='D') assert(side==1 ? out.deriv.l>0.:out.deriv.h<0.);
        accept_box(side,C,b,n,kind,out);
        ++count;
    }
    assert(std::fclose(input)==0 && std::fclose(leaves)==0);
    assert(!std::fetestexcept(FE_INVALID|FE_DIVBYZERO|FE_OVERFLOW));
    assert(count==10192);
    std::printf("Directed replay succeeded for all %d original leaf tests.\n",count);
}
