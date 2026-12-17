// Link-only observer for the matched Gauss hill endpoint checks.
#include "EW.h"
#include <cstdio>
#include <cstdlib>
#include <vector>

using Fields = std::vector<Sarray>;
using Sources = std::vector<Source*>;
using Scalar = float_sw4;
#define ARGS EW* ew, Fields& exact, Fields& field, Scalar& peak, Scalar& l2, Scalar& scale, Sources& src
extern "C" void original(ARGS) asm("__real_" SYMBOL);
extern "C" void capture(ARGS) asm("__wrap_" SYMBOL);
extern "C" void capture(ARGS) {
    original(ew, exact, field, peak, l2, scale, src);
    const char* directory = std::getenv("SW4_FP32_CURVED_FIELDS");
    if (!directory) return;
    int steps = ew->getNumberOfTimeSteps();
    static int call = 0;
    if (++call > 4 || field.empty() || exact.size() != field.size())
        std::abort();
#ifdef ENABLE_CUDA
    if (cudaDeviceSynchronize() != cudaSuccess) std::abort();
#endif
    for (int g = 0; g < int(field.size()); ++g) {
        const bool curved = g >= ew->getNumberOfCartesianGrids() && ew->topographyExists();
        char name[4096];
        if (std::snprintf(name, sizeof name, "%s/%d-%d-%d.bin", directory, call, g, ew->getRank())
                >= int(sizeof name))
            std::abort();
        FILE* out = std::fopen(name, "wb");
        if (!out) std::abort();
        int i0 = ew->m_iStartInt[g], i1 = ew->m_iEndInt[g];
        int j0 = ew->m_jStartInt[g], j1 = ew->m_jEndInt[g];
        int k0 = ew->m_kStartInt[g], k1 = ew->m_kEndInt[g];
        double hdr[] = {double(g), double(ew->getRank()), double(sizeof(Scalar)), double(steps),
            double(steps)*ew->getTimeStep(), double(ew->getTimeStep()), double(ew->mGridSize[g]),
            double(ew->m_zmin[g]), double(i0), double(i1), double(j0), double(j1), double(k0), double(k1),
            double(ew->m_global_nx[g]), double(ew->m_global_ny[g]), double(ew->m_global_nz[g]),
            double(peak), double(l2), double(scale), double(curved)};
        if (std::fwrite(hdr, sizeof(double), 21, out) != 21) std::abort();
        auto save = [&](Sarray& a, int nc) {
            if (a.ncomp() != nc) std::abort();
            std::vector<Scalar> row(i1-i0+1);
            for (int c = 1; c <= nc; ++c)
                for (int k = k0; k <= k1; ++k)
                    for (int j = j0; j <= j1; ++j) {
                        for (int i = i0; i <= i1; ++i) row[i-i0] = a(c,i,j,k);
                        if (std::fwrite(row.data(), sizeof(Scalar), row.size(), out) != row.size())
                            std::abort();
                    }
        };
        save(field[g], 3);
        save(exact[g], 3);
        if (curved) {
            save(ew->mX[g], 1); save(ew->mY[g], 1); save(ew->mZ[g], 1); save(ew->mJ[g], 1);
        }
        if (std::fclose(out)) std::abort();
    }
}
