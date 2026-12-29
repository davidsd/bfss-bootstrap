// The elimination step on hand-made rows payloads (sections `rows`, `exact`, `coordinates`, docs/FILE_FORMATS.md §11.6):
// the solved map of a small rational system and of a system over Q(i), the inconsistency flag when the rows force the
// unit moment to zero, and the exact check (verify_solved) refusing a map with one entry changed.
#include <cstdio>
#include <cstdlib>
#include <string>
#include <vector>

#include "exact/qi.h"
#include "plan/payload.h"
#include "steps/elimination/elimination_step.h"

using namespace mqm;

namespace {

int failures = 0;
#define CHECK(c)                                                                \
  do {                                                                          \
    if (!(c)) {                                                                 \
      std::fprintf(stderr, "%s:%d: CHECK failed: %s\n", __FILE__, __LINE__, #c); \
      ++failures;                                                               \
    }                                                                           \
  } while (0)

using Rows = std::vector<std::vector<std::pair<std::int64_t, exact::QI>>>;

// A rows payload over K keys: the unit sector (one key, 0) and one sector of the other K - 1 keys.
std::vector<std::byte> payload(int K, const Rows& rows) {
  std::vector<std::byte> p;
  plan::put_section(p, "rows", "quantity\tkind\tvalue\nkeys_total\texact\t" + std::to_string(K) + '\n');
  std::string ex = "row\tkey\tvalue\n";
  for (std::size_t r = 0; r < rows.size(); ++r)
    for (const auto& [k, v] : rows[r]) ex += std::to_string(r) + '\t' + std::to_string(k) + '\t' + v.str() + '\n';
  plan::put_section(p, "exact", ex);
  plan::put_section(p, "coordinates", "label\tkeys\tcoordinates\tprobes\tpoints\tpoint_seed\n\t1\tdual\t\t\t0\nX:1\t" +
                                          std::to_string(K - 1) + "\tdual\t\t\t0\n");
  return p;
}

exact::QI q(long re, long im = 0, long den = 1) { return exact::QI(exact::Rational(re) / exact::Rational(den), exact::Rational(im) / exact::Rational(den)); }

// the coefficient of free key j in pivot key k's combination (zero when absent)
exact::QI coef(const steps::elimination::Output& o, std::int64_t k, std::int64_t j) {
  for (const auto& [key, combo] : o.solved)
    if (key == k)
      for (const auto& [f, v] : combo)
        if (f == j) return v;
  return exact::QI();
}

void rational_system() {
  // x1 - 2 x2 = 0, x2 + x3 - 3 x0 = 0: two pivots, two free keys
  const Rows rows = {{{1, q(1)}, {2, q(-2)}}, {{2, q(1)}, {3, q(1)}, {0, q(-3)}}};
  steps::elimination::Input in;
  in.rows_payload = payload(4, rows);
  const steps::elimination::Output o = steps::elimination::run(in);
  CHECK(o.rank == 2 && o.free_keys.size() == 2 && !o.inconsistent);
  CHECK(steps::elimination::verify_solved(rows, o));
  // the map changed in one entry is refused
  steps::elimination::Output bad = o;
  CHECK(!bad.solved.empty() && !bad.solved.front().second.empty());
  if (!bad.solved.empty() && !bad.solved.front().second.empty()) {
    bad.solved.front().second.front().second += q(1, 0, 7);
    CHECK(!steps::elimination::verify_solved(rows, bad));
  }
  std::printf("rational: rank %lld, free %zu, %d primes\n", static_cast<long long>(o.rank), o.free_keys.size(), o.primes);
}

void gaussian_system() {
  // x1 - i x2 = 0, (1 + i) x3 - x0 = 0: x1 = i x2 and x3 = (1 - i)/2 x0 when x2 and x0 are free
  const Rows rows = {{{1, q(1)}, {2, q(0, -1)}}, {{3, q(1, 1)}, {0, q(-1)}}};
  steps::elimination::Input in;
  in.rows_payload = payload(4, rows);
  const steps::elimination::Output o = steps::elimination::run(in);
  CHECK(o.rank == 2 && o.free_keys.size() == 2 && !o.inconsistent);
  CHECK(steps::elimination::verify_solved(rows, o));
  // the free keys are the later columns of each equation's pair or the earlier: check whichever map was chosen solves
  // the rows (verify_solved), and that a Gaussian coefficient appears
  bool imaginary = false;
  for (const auto& [k, combo] : o.solved)
    for (const auto& [j, v] : combo) imaginary = imaginary || !v.im().is_zero();
  CHECK(imaginary);
  steps::elimination::Output bad = o;
  if (!bad.solved.empty() && !bad.solved.front().second.empty()) {
    bad.solved.front().second.front().second += q(0, 1, 3);  // only the imaginary part changed
    CHECK(!steps::elimination::verify_solved(rows, bad));
  }
  std::printf("gaussian: rank %lld, free %zu, x1 in x2: %s, %d primes\n", static_cast<long long>(o.rank), o.free_keys.size(),
              coef(o, 1, 2).str().c_str(), o.primes);
}

void inconsistent_system() {
  // x0 - x1 = 0 and x1 = 0 force the unit moment x0 to zero
  const Rows rows = {{{0, q(1)}, {1, q(-1)}}, {{1, q(1)}}};
  steps::elimination::Input in;
  in.rows_payload = payload(3, rows);
  const steps::elimination::Output o = steps::elimination::run(in);
  CHECK(o.inconsistent);
  const std::vector<std::byte> ok_payload = payload(3, {{{0, q(1)}, {1, q(-1)}}});
  steps::elimination::Input in2;
  in2.rows_payload = ok_payload;
  CHECK(!steps::elimination::run(in2).inconsistent);
  std::printf("inconsistent: flagged %d\n", o.inconsistent ? 1 : 0);
}

}  // namespace

int main() {
  rational_system();
  gaussian_system();
  inconsistent_system();
  if (failures) std::fprintf(stderr, "elimination_step: %d checks failed\n", failures);
  return failures ? EXIT_FAILURE : EXIT_SUCCESS;
}
