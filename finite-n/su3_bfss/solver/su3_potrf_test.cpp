/* su3_potrf_test.cpp (2026-12-02): ddk::potrf_lower against the bundled MPLAPACK's Rpotrf("Lower"), bit
   for bit (the whole array, so the untouched upper triangle and the padding rows of lda > n are checked too) and the
   info on a matrix that is not positive definite, at 1 thread and at all threads, with both thread policies (X/Z factors and
   Schur complement, 2026-12-02); then the time of each.
   Build inside a configured and built tree (the solver's flags: -O2 -funroll-all-loops -ffp-contract=off):
     g++ -O2 -funroll-all-loops -ffp-contract=off -fopenmp -I. -Implapack -Iexternal/i/QD/include \
         su3_potrf_test.cpp mplapack/sdpa_dd-*.o -Lexternal/i/QD/lib -lqd -lm
   usage: su3_potrf_test [timing sizes ...] */
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>
#include <omp.h>
#include "sdpa_ddkern.cpp"
using namespace sdpa;

static double rnd() { return (double)rand() / RAND_MAX - 0.5; }
static dd_real rdd() { return dd_real(rnd()) + dd_real(rnd()) * 1e-17; }

/* symmetric, diagonally dominant (so positive definite) unless neg >= 0, with zeros by pattern:
   0 dense, 1 about 70 % zeros, 2 two diagonal blocks (exact zeros in L), 3 arrow (last rows dense, the rest diagonal) */
static void make(int n, int lda, int pat, int neg, std::vector<dd_real> &A) {
    A.assign((size_t)lda * n, dd_real(0.0));
    for (size_t i = 0; i < A.size(); i++) A[i] = rdd() * 1e3; /* garbage above the diagonal and in the padding */
    for (int j = 0; j < n; j++) {
        for (int i = j; i < n; i++) {
            dd_real v = rdd();
            bool z = false;
            if (pat == 1) z = (rand() % 10) < 7;
            if (pat == 2) z = (i < n / 2) != (j < n / 2);
            if (pat == 3) z = (i < n - 8 && j < n - 8);
            if (i == j) v = dd_real((double)n) + rdd();
            else if (z) v = 0.0;
            A[i + (size_t)lda * j] = v;
        }
    }
    if (neg >= 0 && neg < n) A[neg + (size_t)lda * neg] = dd_real(-1.0);
}

static double now() { return omp_get_wtime(); }

int main(int argc, char **argv) {
    srand(20261202);
    const int maxth = omp_get_max_threads();
    printf("potrf_enabled %d  threads %d  tile rows %d\n", (int)ddk::potrf_enabled(), maxth,
#if DDK_VEC
           (int)ddk::TR
#else
           0
#endif
    );
    int bad = 0, cases = 0;
    const int sizes[] = {1, 2, 5, 17, 63, 64, 65, 66, 67, 100, 127, 128, 129, 130, 131, 200, 257, 333, 500, 777};
    for (int n : sizes) {
        for (int pat = 0; pat < 4; pat++) {
            for (int pad = 0; pad < 2; pad++) {
                for (int negc = 0; negc < 2; negc++) {
                    if (negc && pat != 0) continue;
                    const int lda = n + (pad ? 3 : 0);
                    const int neg = negc ? (n * 2) / 3 : -1;
                    std::vector<dd_real> A0, R, M;
                    make(n, lda, pat, neg, A0);
                    R = A0;
                    mplapackint i1 = 0, i2 = 0;
                    omp_set_num_threads(maxth);
                    Rpotrf("Lower", n, R.data(), lda, i1);
                    for (int th : {1, maxth}) {
                        for (int schur = 0; schur < 2; schur++) { /* both thread policies (2026-12-02) */
                        omp_set_num_threads(th);
                        M = A0;
                        ddk::potrf_lower(n, M.data(), lda, i2, schur != 0);
                        cases++;
                        if (i1 != i2 || memcmp(R.data(), M.data(), R.size() * sizeof(dd_real)) != 0) {
                            bad++;
                            size_t first = 0;
                            while (first < R.size() && memcmp(&R[first], &M[first], sizeof(dd_real)) == 0) first++;
                            printf("DIFFER n %d pattern %d lda %d neg %d threads %d schur %d: info %ld vs %ld, first entry %zu\n", n, pat, lda, neg,
                                   th, schur, (long)i1, (long)i2, first);
                        }
                        }
                    }
                }
            }
        }
    }
    printf("bit-for-bit: %d of %d cases identical\n", cases - bad, cases);
    omp_set_num_threads(maxth);
    std::vector<int> tsz;
    for (int a = 1; a < argc; a++) tsz.push_back(atoi(argv[a]));
    for (int n : tsz) {
        std::vector<dd_real> A0, M;
        make(n, n, 0, -1, A0);
        for (int th : {1, maxth}) {
            omp_set_num_threads(th);
            double best[3] = {1e30, 1e30, 1e30};
            for (int rep = 0; rep < 3; rep++) {
                for (int w = 0; w < 3; w++) {
                    M = A0;
                    mplapackint info = 0;
                    const double t0 = now();
                    if (w == 0) Rpotrf("Lower", n, M.data(), n, info);
                    else ddk::potrf_lower(n, M.data(), n, info, w == 2);
                    const double t = now() - t0;
                    if (t < best[w]) best[w] = t;
                }
            }
            printf("timing n %5d threads %2d: Rpotrf %8.4f s  potrf_lower %8.4f s (%.2fx)  Schur policy %8.4f s (%.2fx)\n", n, th, best[0],
                   best[1], best[0] / best[1], best[2], best[0] / best[2]);
            fflush(stdout);
        }
    }
    return bad ? 1 : 0;
}
