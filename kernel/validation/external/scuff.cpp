// One triangle pair through SCUFF-EM's panel-panel integrals: prints the best µs per 3 x 3 block (nine half-RWG
// pairs) with a fresh cache of frequency-independent integrals (one frequency) and with that cache filled (later
// frequencies), then the EFIE values H[0] of the block.
#include <algorithm>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <libhrutil.h>
#include "libscuff.h"
#include "libscuffInternals.h"
using namespace scuff;

int main(int argc, char **argv) {
    int reps = argc == 21 ? std::atoi(argv[2]) : 0;
    if (reps < 1) { std::fprintf(stderr, "usage: scuff k reps>0 x1 y1 z1 ... (two triangles, 18 numbers)\n"); return 2; }
    double k = std::atof(argv[1]);
    dVec V(18);
    for (int i = 0; i < 18; ++i) V[i] = std::atof(argv[3 + i]);
    RWGSurface *S = new RWGSurface(V, iVec{0, 1, 2, 3, 4, 5});
    GetPPIArgStruct A;
    InitGetPPIArgs(&A);
    A.Sa = A.Sb = S;
    A.npa = 0;
    A.npb = 1;
    A.k = cdouble(k, 0.0);
    cdouble H[9];
    std::vector<FIPPICache *> C(reps);
    for (auto &c : C) c = new FIPPICache();
    double best[2] = {1e300, 1e300};
    for (int warm = 0; warm < 2; ++warm)
        for (int r = 0; r < reps; ++r) {
            A.opFC = C[warm ? 0 : r];
            auto t0 = std::chrono::steady_clock::now();
            for (int i = 0; i < 9; ++i) {
                A.iQa = i/3;
                A.iQb = i%3;
                GetPanelPanelInteractions(&A);
                H[i] = A.H[0];
            }
            double t = std::chrono::duration<double, std::micro>(std::chrono::steady_clock::now() - t0).count();
            best[warm] = std::min(best[warm], t);
        }
    std::printf("%.6g %.6g", best[0], best[1]);
    for (const cdouble &h : H) std::printf(" %.17g %.17g", real(h), imag(h));
    std::printf("\n");
    for (FIPPICache *c : C) delete c;
    delete S;
    return 0;
}
