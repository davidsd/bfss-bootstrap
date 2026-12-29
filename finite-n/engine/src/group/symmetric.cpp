#include "group/symmetric.h"

#include <algorithm>
#include <functional>
#include <map>
#include <stdexcept>

namespace mqm::group {
namespace {

std::int64_t checked_add(std::int64_t a, std::int64_t b) {
  std::int64_t r;
  if (__builtin_add_overflow(a, b, &r)) throw std::overflow_error("symmetric group: overflow");
  return r;
}
std::int64_t checked_mul(std::int64_t a, std::int64_t b) {
  std::int64_t r;
  if (__builtin_mul_overflow(a, b, &r)) throw std::overflow_error("symmetric group: overflow");
  return r;
}

// Every partition of n (non-increasing parts) with at most max_parts parts.
const std::vector<std::vector<int>>& partitions(int n, int max_parts) {
  thread_local std::map<std::pair<int, int>, std::vector<std::vector<int>>> cache;
  const auto key = std::make_pair(n, max_parts);
  const auto it = cache.find(key);
  if (it != cache.end()) return it->second;
  std::vector<std::vector<int>> out;
  std::vector<int> parts;
  std::function<void(int, int)> extend = [&](int rest, int top) {
    if (rest == 0) {
      out.push_back(parts);
      return;
    }
    if (static_cast<int>(parts.size()) >= max_parts) return;
    for (int k = std::min(rest, top); k > 0; --k) {
      parts.push_back(k);
      extend(rest - k, k);
      parts.pop_back();
    }
  };
  extend(n, n);
  return cache.emplace(key, std::move(out)).first->second;
}

std::vector<int> squared(const std::vector<int>& cycles) {  // the cycle type of pi^2
  std::vector<int> out;
  for (int k : cycles) {
    if (k % 2) out.push_back(k);
    else out.push_back(k / 2), out.push_back(k / 2);
  }
  std::sort(out.rbegin(), out.rend());
  return out;
}

std::int64_t gl_trace(const std::vector<int>& cycles, int n, bool twisted) {
  int total = 0;
  for (int k : cycles) total += k;
  std::int64_t s = 0;
  if (twisted) {
    const std::vector<int> sq = squared(cycles);
    for (const auto& lam : partitions(total, n)) s = checked_add(s, symmetric_character(lam, sq));
    return (total % 2) ? -s : s;
  }
  for (const auto& lam : partitions(total, n)) {
    const std::int64_t c = symmetric_character(lam, cycles);
    s = checked_add(s, checked_mul(c, c));
  }
  return s;
}

std::int64_t binomial(int m, int r) {
  std::int64_t b = 1;
  for (int i = 1; i <= r; ++i) b = b * (m - r + i) / i;
  return b;
}

}  // namespace

std::int64_t symmetric_character(const std::vector<int>& lambda_in, const std::vector<int>& nu) {
  thread_local std::map<std::pair<std::vector<int>, std::vector<int>>, std::int64_t> memo;
  std::vector<int> lambda;
  for (int x : lambda_in)
    if (x) lambda.push_back(x);
  if (nu.empty()) return lambda.empty() ? 1 : 0;
  const auto key = std::make_pair(lambda, nu);
  const auto hit = memo.find(key);
  if (hit != memo.end()) return hit->second;
  const int k = nu[0];
  const std::vector<int> rest(nu.begin() + 1, nu.end());
  const int n = static_cast<int>(lambda.size());
  std::vector<int> beta(static_cast<std::size_t>(n));
  for (int i = 0; i < n; ++i) beta[static_cast<std::size_t>(i)] = lambda[static_cast<std::size_t>(i)] + (n - 1 - i);
  std::int64_t total = 0;
  for (int b : beta) {
    const int nb = b - k;
    if (nb < 0 || std::find(beta.begin(), beta.end(), nb) != beta.end()) continue;
    int jumped = 0;
    for (int x : beta) jumped += (nb < x && x < b) ? 1 : 0;
    std::vector<int> nw;
    for (int x : beta)
      if (x != b) nw.push_back(x);
    nw.push_back(nb);
    std::sort(nw.rbegin(), nw.rend());
    const int m = static_cast<int>(nw.size());
    std::vector<int> mu;
    for (int j = 0; j < m; ++j) {
      const int v = nw[static_cast<std::size_t>(j)] - (m - 1 - j);
      if (v) mu.push_back(v);
    }
    const std::int64_t c = symmetric_character(mu, rest);
    total = (jumped % 2) ? checked_add(total, -c) : checked_add(total, c);
  }
  memo.emplace(key, total);
  return total;
}

std::int64_t adjoint_invariant_trace(std::vector<int> cycles, int n, bool twisted) {
  if (n < 2) throw std::invalid_argument("adjoint_invariant_trace: SU(N) needs N >= 2");
  std::sort(cycles.rbegin(), cycles.rend());
  thread_local std::map<std::tuple<std::vector<int>, int, bool>, std::int64_t> memo;
  const auto key = std::make_tuple(cycles, n, twisted);
  const auto hit = memo.find(key);
  if (hit != memo.end()) return hit->second;
  std::map<int, int, std::greater<int>> counts;
  for (int k : cycles) ++counts[k];
  std::vector<std::pair<int, int>> lengths(counts.begin(), counts.end());
  std::int64_t total = 0;
  std::vector<int> kept;
  // Moebius inversion over the sub-multisets of cycles: a removed k-cycle weighs (-1)^(k+1) (twisted) or -1
  std::function<void(std::size_t, std::int64_t)> walk = [&](std::size_t i, std::int64_t weight) {
    if (i == lengths.size()) {
      std::vector<int> sorted = kept;
      std::sort(sorted.rbegin(), sorted.rend());
      total = checked_add(total, checked_mul(weight, gl_trace(sorted, n, twisted)));
      return;
    }
    const auto [k, m] = lengths[i];
    const std::int64_t b = twisted ? (((k + 1) % 2) ? -1 : 1) : -1;
    for (int removed = 0; removed <= m; ++removed) {
      const std::size_t before = kept.size();
      for (int t = 0; t < m - removed; ++t) kept.push_back(k);
      std::int64_t w = checked_mul(weight, binomial(m, removed));
      for (int t = 0; t < removed; ++t) w = checked_mul(w, b);
      walk(i + 1, w);
      kept.resize(before);
    }
  };
  walk(0, 1);
  memo.emplace(key, total);
  return total;
}

}  // namespace mqm::group
