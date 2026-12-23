// Run through m1_mesh.py. The included solver comes unchanged from quartic.cpp.
// Only the diagnostic comparison on row 1466 uses a different input grid.
#ifdef M1_DIRECTED
#include <directed.hpp>
#include "transcendentals.inc"
#else
#include <interval.hpp>
#endif
#include "solver.inc"

static std::vector<Step> uniform_x(int n) {
    std::vector<Step> grid;
    for (int i = 1; i <= n; ++i) {
        double left = 1. - double(i) / n;
        double right = 1. - double(i - 1) / n;
        double r0 = 1. - right * right, r1 = 1. - left * left;
        I dr = I(r1) - r0;
        I weight = 2. * (I(right) - left) / root(2. - sq(I(left,right)));
        grid.push_back({r0, r1, I(r0,r1), dr, dr/I(r1), weight});
    }
    return grid;
}

static void emit(const char *label, const Output &v) {
    std::printf("%s %a %a %a %a\n",label,v.value.l,v.value.h,v.deriv.l,v.deriv.h);
}

int main() {
    static_assert(std::numeric_limits<double>::digits == 53);
#ifdef M1_DIRECTED
    assert(std::fesetround(FE_UPWARD) == 0);
    assert(plus_hi(1., 0x1p-54) == up(1.));
    assert(plus_hi(-1.,-0x1p-54) == -1.);
    assert(times_hi(0x1p-1022,0x1p-53) == std::numeric_limits<double>::denorm_min());
    assert(times_hi(-0x1p-1022,0x1p-53) == 0.);
#else
    assert(std::fegetround() == FE_TONEAREST);
#endif
    std::feclearexcept(FE_ALL_EXCEPT);
    for (int j = 0; j <= 6; ++j) {
        int n = 64 << j;
        auto steps = mesh(n);
        assert(int(steps.size()) == n);
        for (int i = 1; i <= n; ++i) {
            const auto &s = steps[i-1];
            assert(s.r.l == s.r0 && s.r.h == s.r1);
            std::printf("%d %d %a %a %a %a %a %a %a %a\n", n, i, s.r0, s.r1,
                        s.dr.l, s.dr.h, s.dr_over_r1.l, s.dr_over_r1.h,
                        s.weight.l, s.weight.h);
        }
    }
    int side, n;
    char kind;
    I C, b;
    assert(std::scanf("%d %la %la %la %la %d %c",
                      &side,&C.l,&C.h,&b.l,&b.h,&n,&kind) == 7);
    assert(side == 1 && n == 64 && kind == 'I');
    assert(C.l == 3. && C.h == 4. && b.l == 9./32 && b.h == 39./128);
    auto actual = bound(mesh(n), C, b);
    auto control = bound(uniform_x(n), C, b);
    assert(actual.value.l > 0.);
    assert(control.value.l <= 0. && control.value.h >= 0.);
    assert(control.deriv.l <= 0. && control.deriv.h >= 0.);
    emit("piecewise", actual);
    emit("uniform", control);
    assert(!std::fetestexcept(FE_INVALID | FE_DIVBYZERO | FE_OVERFLOW));
}
