/* unit test of sdpa_ddkern (2026-11-29): axpy and gemm against QD's scalar operators bit for bit,
   the dots against the scalar sum to 1e-28. Build: g++ -O2 -ffp-contract=off -I<QD include> ddk_test.cpp -L<QD lib> -lqd */
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>
#include <qd/dd_real.h>
#include "sdpa_ddkern.cpp"
using namespace sdpa;

static double rnd() { return (double)rand() / RAND_MAX - 0.5; }
static dd_real rdd(int spread) {
    dd_real x = dd_real(rnd()) * dd_real(rnd()) + dd_real(rnd()) * 1e-17;
    return x * dd_real(ldexp(1.0, (rand() % (2 * spread + 1)) - spread));
}

int main() {
    srand(12345);
    printf("kernels enabled: %d\n", (int)ddk::enabled());
    int bad = 0;
    for (int n : {1, 2, 3, 4, 5, 6, 7, 8, 13, 37, 64, 131}) {
        const size_t nn = (size_t)n * n;
        std::vector<dd_real> A(nn), B(nn), C(nn), R(nn), Y(nn), Y2(nn);
        for (size_t i = 0; i < nn; i++) A[i] = rdd(20), B[i] = (rand() % 11 == 0) ? dd_real(0.0) : rdd(20), Y[i] = Y2[i] = rdd(20);
        // axpy
        dd_real alpha = rdd(5);
        ddk::axpy(nn, alpha, A.data(), Y.data());
        for (size_t i = 0; i < nn; i++) Y2[i] += alpha * A[i];
        if (memcmp(Y.data(), Y2.data(), nn * sizeof(dd_real))) bad++, printf("axpy differs at n = %d\n", n);
        // gemm against the reference loop of Rgemm_NN (alpha 1, beta 0)
        ddk::gemm(n, A.data(), B.data(), C.data());
        for (size_t i = 0; i < nn; i++) R[i] = 0.0;
        for (int j = 0; j < n; j++)
            for (int l = 0; l < n; l++)
                if (B[l + (size_t)n * j] != 0.0) {
                    dd_real temp = dd_real(1.0) * B[l + (size_t)n * j];
                    for (int i = 0; i < n; i++) R[i + (size_t)n * j] += temp * A[i + (size_t)n * l];
                }
        {
            const char *ex = getenv("SDPA_DDK_EXACT");
            if (!ddk::enabled() || (ex && ex[0] == '1')) {
                if (memcmp(C.data(), R.data(), nn * sizeof(dd_real))) bad++, printf("gemm differs at n = %d\n", n);
            } else {
                for (int j = 0; j < n; j++)
                    for (int i = 0; i < n; i++) {
                        dd_real sc = 0.0;
                        for (int l = 0; l < n; l++) sc += abs(B[l + (size_t)n * j] * A[i + (size_t)n * l]);
                        dd_real d = abs(C[i + (size_t)n * j] - R[i + (size_t)n * j]);
                        if (sc > 0.0 && d / sc > 1e-28) { bad++, printf("gemm (fast) off by %.3e at n = %d (%d, %d)\n", to_double(d / sc), n, i, j); goto gdone; }
                    }
            gdone:;
            }
        }
        // the pair sums over the upper triangle against A . (G) with G symmetrized, 1..7 G's at once
        for (int nq = 1; nq <= 7; nq++) {
            std::vector<std::vector<dd_real> > G(nq, std::vector<dd_real>(nn));
            std::vector<ddk::PairAcc> acc(nq);
            std::vector<dd_real> ref(nq, dd_real(0.0)), scale(nq, dd_real(0.0));
            ddk::acc_zero(acc.data(), nq);
            // A symmetric for this test
            std::vector<dd_real> S(nn);
            for (int a = 0; a < n; a++) for (int b = 0; b < n; b++) S[a + (size_t)n * b] = A[(a < b ? a : b) + (size_t)n * (a < b ? b : a)];
            for (int q = 0; q < nq; q++) {
                for (size_t i = 0; i < nn; i++) G[q][i] = rdd(10);
                for (size_t i = 0; i < nn; i++) ref[q] += S[i] * G[q][i], scale[q] += abs(S[i] * G[q][i]);
                ddk::symmetrize_upper(n, G[q].data());
            }
            for (int b = 0; b < n; b++) {
                std::vector<const dd_real *> gp(nq);
                std::vector<ddk::PairAcc *> ap(nq);
                for (int q = 0; q < nq; q++) gp[q] = G[q].data() + (size_t)n * b, ap[q] = &acc[q];
                ddk::dot_cols(b + 1, S.data() + (size_t)n * b, gp.data(), ap.data(), nq);
            }
            for (int q = 0; q < nq; q++) {
                dd_real d = abs(ddk::acc_value(acc[q]) - ref[q]) / scale[q];
                if (d > 1e-28) bad++, printf("pair sum off by %.3e (n = %d, nq = %d, q = %d)\n", to_double(d), n, nq, q);
            }
        }
        // plain dot
        dd_real s = 0.0, sc = 0.0;
        for (size_t i = 0; i < nn; i++) s += A[i] * Y[i], sc += abs(A[i] * Y[i]);
        dd_real d = abs(ddk::dot(nn, A.data(), Y.data()) - s) / sc;
        if (d > 1e-28) bad++, printf("dot off by %.3e (n = %d)\n", to_double(d), n);
    }
    printf(bad ? "ddk test: %d FAILURES\n" : "ddk test: all pass\n", bad);
    return bad != 0;
}
