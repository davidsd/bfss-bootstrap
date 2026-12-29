/* su3_dotk_test.cpp (2026-12-02): ddk::dotk (several inner products at once, one vector lane each)
   against the bundled MPLAPACK's Rdot(len, x[q], 1, y, 1), bit for bit, over lengths 0 .. 70000, 1 .. 20 products at
   once (16 is the vector form's limit; more go through the scalar loop), and data with mixed signs and magnitudes,
   exact cancellations, zeros, and words whose low part is zero; then the time of 16 products by Rdot, by the
   eight-lane ddk::dot (another order) and by dotk.
   Build inside a configured and built tree (the solver's flags: -O2 -funroll-all-loops -ffp-contract=off):
     g++ -O2 -funroll-all-loops -ffp-contract=off -fopenmp -I. -Implapack -Iexternal/i/QD/include \
         su3_dotk_test.cpp mplapack/sdpa_dd-*.o -Lexternal/i/QD/lib -lqd -lm
   usage: su3_dotk_test [timing lengths ...] */
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <cstring>
#include <vector>
#include <omp.h>
#include "sdpa_ddkern.cpp"
using namespace sdpa;

static double rnd() { return (double)rand() / RAND_MAX - 0.5; }

/* kind 0: O(1) values; 1: magnitudes over 1e-150 .. 1e150 with both signs; 2: about half zeros; 3: plain doubles (low
   word zero) and small integers */
static dd_real rdd(int kind) {
    switch (kind) {
    case 1: return (dd_real(rnd()) + dd_real(rnd()) * 1e-17) * pow(10.0, (double)(rand() % 301 - 150));
    case 2: return (rand() % 2) ? dd_real(0.0) : dd_real(rnd()) + dd_real(rnd()) * 1e-17;
    case 3: return (rand() % 2) ? dd_real((double)(rand() % 7 - 3)) : dd_real(rnd());
    default: return dd_real(rnd()) + dd_real(rnd()) * 1e-17;
    }
}

int main(int argc, char **argv) {
    srand(20261202);
    printf("dotk_enabled %d  DOTK %d  lanes per register %d\n", (int)ddk::dotk_enabled(), (int)ddk::DOTK,
#if DDK_VEC
           (int)ddk::VP::L
#else
           0
#endif
    );
    const int lens[] = {0, 1, 2, 3, 4, 5, 7, 16, 17, 64, 100, 625, 1600, 4096, 68644};
    int bad = 0, cases = 0;
    for (int len : lens) {
        for (int kind = 0; kind < 5; kind++) {
            for (int nq = 1; nq <= 20; nq++) {
                const int L = len > 0 ? len : 1;
                std::vector<std::vector<dd_real>> X(nq, std::vector<dd_real>(L));
                std::vector<dd_real> y(L);
                for (int i = 0; i < L; i++) y[i] = rdd(kind == 4 ? 0 : kind);
                for (int q = 0; q < nq; q++) {
                    for (int i = 0; i < L; i++) X[q][i] = rdd(kind == 4 ? 0 : kind);
                }
                if (kind == 4) { /* exact cancellation: lane q = -lane q-1, and a lane equal to y */
                    for (int q = 1; q < nq; q += 2) {
                        for (int i = 0; i < L; i++) X[q][i] = -X[q - 1][i];
                    }
                    if (nq > 2) X[2] = y;
                }
                std::vector<const dd_real *> xp(nq);
                for (int q = 0; q < nq; q++) xp[q] = X[q].data();
                std::vector<dd_real> got(nq), want(nq);
                ddk::dotk(len, xp.data(), y.data(), got.data(), nq);
                for (int q = 0; q < nq; q++) want[q] = Rdot(len, X[q].data(), 1, y.data(), 1);
                cases++;
                if (memcmp(got.data(), want.data(), sizeof(dd_real) * nq) != 0) {
                    bad++;
                    if (bad <= 10) {
                        for (int q = 0; q < nq; q++) {
                            if (memcmp(&got[q], &want[q], sizeof(dd_real)) != 0) {
                                printf("DIFF len %d kind %d nq %d q %d: %.17e %.17e vs %.17e %.17e\n", len, kind, nq, q,
                                       got[q].x[0], got[q].x[1], want[q].x[0], want[q].x[1]);
                                break;
                            }
                        }
                    }
                }
            }
        }
    }
    printf("bit-for-bit: %d of %d cases identical\n", cases - bad, cases);

    /* time: 16 products of length len with one y, repeated to about 0.3 s each */
    std::vector<int> tl;
    for (int a = 1; a < argc; a++) tl.push_back(atoi(argv[a]));
    for (int len : tl) {
        const int nq = ddk::DOTK;
        std::vector<std::vector<dd_real>> X(nq, std::vector<dd_real>(len));
        std::vector<dd_real> y(len);
        for (int i = 0; i < len; i++) y[i] = rdd(0);
        for (int q = 0; q < nq; q++) for (int i = 0; i < len; i++) X[q][i] = rdd(0);
        std::vector<const dd_real *> xp(nq);
        for (int q = 0; q < nq; q++) xp[q] = X[q].data();
        std::vector<dd_real> out(nq);
        const int reps = 1 + (int)(2e7 / ((double)len * nq));
        double sink = 0.0;
        double t0 = omp_get_wtime();
        for (int r = 0; r < reps; r++) {
            for (int q = 0; q < nq; q++) out[q] = Rdot(len, X[q].data(), 1, y.data(), 1);
            sink += out[0].x[0];
        }
        const double t_rdot = (omp_get_wtime() - t0) / reps;
        t0 = omp_get_wtime();
        for (int r = 0; r < reps; r++) {
            for (int q = 0; q < nq; q++) out[q] = ddk::dot((size_t)len, X[q].data(), y.data());
            sink += out[0].x[0];
        }
        const double t_dot8 = (omp_get_wtime() - t0) / reps;
        t0 = omp_get_wtime();
        for (int r = 0; r < reps; r++) {
            ddk::dotk(len, xp.data(), y.data(), out.data(), nq);
            sink += out[0].x[0];
        }
        const double t_dotk = (omp_get_wtime() - t0) / reps;
        printf("timing len %6d x %d: Rdot %9.2f us  dot (8 lanes, other order) %9.2f us  dotk %9.2f us  "
               "dotk vs Rdot %.2fx  vs dot %.2fx  (%g)\n",
               len, nq, t_rdot * 1e6, t_dot8 * 1e6, t_dotk * 1e6, t_rdot / t_dotk, t_dot8 / t_dotk, sink * 0.0);
    }
    return bad != 0;
}
