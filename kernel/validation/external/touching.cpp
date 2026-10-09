// One touching triangle pair through DIRECTFN or DEMCEM: prints the best µs per call and the kernel values.
#include <algorithm>
#include <chrono>
#include <complex>
#include <cstdio>
#include <cstdlib>
#include <functional>
#include <memory>
#include <string>
#include "directfn_algorithm_ea.h"
#include "directfn_algorithm_st.h"
#include "directfn_algorithm_va.h"
#include "directfn_kernel_tri.h"
using namespace Directfn;
using cd = std::complex<double>;
using R = const double[];
void demcem_ws_st_rwg(R, R, R, const cd, const int, cd[]);
void demcem_ws_ea_rwg(R, R, R, R, const cd, const int, const int, cd[]);
void demcem_ss_ea_rwg(R, R, R, R, const cd, const int, const int, cd[]);
void demcem_ss_ea_nxrwg(R, R, R, R, const cd, const int, const int, cd[]);
void demcem_ws_va_rwg(R, R, R, R, R, const cd, const int, const int, const int, cd[]);
void demcem_ss_va_rwg(R, R, R, R, R, const cd, const int, const int, const int, cd[]);
void demcem_ss_va_nxrwg(R, R, R, R, R, const cd, const int, const int, const int, cd[]);

static double r[5][3];

template <class Alg> static std::function<const cd *()> dfn(double k, int n, int np) {
    std::shared_ptr<Alg> a(new Alg());
    SingularContour3xn c;
    if (np == 3) c.set_points(r[0], r[1], r[2]);
    else if (np == 4) c.set_points(r[0], r[1], r[2], r[3]);
    else c.set_points(r[0], r[1], r[2], r[3], r[4]);
    a->set_wavenumber(k);
    a->set(c);
    a->set_Gaussian_orders_4(n, n, n, n);
    return [a] { a->calc_Iss(); return a->Iss(); };
}

int main(int argc, char **argv) {
    if (argc < 15) { std::fprintf(stderr, "usage: touching dfn|dem st|ea|va const|ws|ss|nxss k N reps x1 y1 z1 ...\n"); return 2; }
    std::string code = argv[1], cls = argv[2], ker = argv[3];
    double k = std::atof(argv[4]);
    int n = std::atoi(argv[5]), reps = std::atoi(argv[6]), np = (argc - 7)/3, m = 9;
    for (int i = 0; i < np && i < 5; ++i) for (int j = 0; j < 3; ++j) r[i][j] = std::atof(argv[7 + 3*i + j]);
    cd I[9];
    std::function<const cd *()> f;
    if (code == "dfn") {
        m = ker == "const" ? 1 : 9;
        if (cls == "st" && ker == "ws") f = dfn<Triangular_ST<TriangularKernel_RWG_WS>>(k, n, np);
        else if (cls == "st" && ker == "const") f = dfn<Triangular_ST<TriangularKernel_Constant_ST>>(k, n, np);
        else if (cls == "ea" && ker == "ws") f = dfn<Triangular_EA<TriangularKernel_RWG_WS>>(k, n, np);
        else if (cls == "ea" && ker == "ss") f = dfn<Triangular_EA<TriangularKernel_RWG_SS>>(k, n, np);
        else if (cls == "ea" && ker == "nxss") f = dfn<Triangular_EA<TriangularKernel_nxRWG_SS>>(k, n, np);
        else if (cls == "ea" && ker == "const") f = dfn<Triangular_EA<TriangularKernel_Constant_EA>>(k, n, np);
        else if (cls == "va" && ker == "ws") f = dfn<Triangular_VA<TriangularKernel_RWG_WS>>(k, n, np);
        else if (cls == "va" && ker == "ss") f = dfn<Triangular_VA<TriangularKernel_RWG_SS>>(k, n, np);
        else if (cls == "va" && ker == "nxss") f = dfn<Triangular_VA<TriangularKernel_nxRWG_SS>>(k, n, np);
        else if (cls == "va" && ker == "const") f = dfn<Triangular_VA<TriangularKernel_Constant_VA>>(k, n, np);
    } else if (code == "dem") {
        cd kc(k, 0.0);
        if (cls == "st" && ker == "ws") f = [&] { demcem_ws_st_rwg(r[0], r[1], r[2], kc, n, I); return I; };
        else if (cls == "ea" && ker == "ws") f = [&] { demcem_ws_ea_rwg(r[0], r[1], r[2], r[3], kc, n, n, I); return I; };
        else if (cls == "ea" && ker == "ss") f = [&] { demcem_ss_ea_rwg(r[0], r[1], r[2], r[3], kc, n, n, I); return I; };
        else if (cls == "ea" && ker == "nxss") f = [&] { demcem_ss_ea_nxrwg(r[0], r[1], r[2], r[3], kc, n, n, I); return I; };
        else if (cls == "va" && ker == "ws") f = [&] { demcem_ws_va_rwg(r[0], r[1], r[2], r[3], r[4], kc, n, n, n, I); return I; };
        else if (cls == "va" && ker == "ss") f = [&] { demcem_ss_va_rwg(r[0], r[1], r[2], r[3], r[4], kc, n, n, n, I); return I; };
        else if (cls == "va" && ker == "nxss") f = [&] { demcem_ss_va_nxrwg(r[0], r[1], r[2], r[3], r[4], kc, n, n, n, I); return I; };
    }
    if (!f) { std::fprintf(stderr, "touching: no %s kernel %s for class %s\n", code.c_str(), ker.c_str(), cls.c_str()); return 2; }
    double best = 1e300;
    const cd *v = nullptr;
    for (int i = 0; i < reps; ++i) {
        auto t0 = std::chrono::steady_clock::now();
        v = f();
        best = std::min(best, std::chrono::duration<double, std::micro>(std::chrono::steady_clock::now() - t0).count());
    }
    std::printf("%.6g", best);
    for (int i = 0; i < m; ++i) std::printf(" %.17g %.17g", v[i].real(), v[i].imag());
    std::printf("\n");
    return 0;
}
