#include "tensor/modp_network.h"

#include <algorithm>
#include <limits>
#include <stdexcept>
#include <string>

namespace mqm::modp {

std::size_t Tensor::size() const {
  std::size_t s = 1;
  for (int d : dims) s *= static_cast<std::size_t>(d);
  return s;
}

namespace {

// Row-major strides of a shape.
std::vector<std::size_t> strides_of(const std::vector<int>& dims) {
  std::vector<std::size_t> s(dims.size(), 1);
  for (int k = static_cast<int>(dims.size()) - 2; k >= 0; --k) s[k] = s[k + 1] * static_cast<std::size_t>(dims[k + 1]);
  return s;
}

// The tensor's data with its indices reordered to `order` (positions into t.labels).
std::vector<std::uint64_t> permuted(const Tensor& t, const std::vector<int>& order) {
  const std::size_t n = t.size();
  std::vector<std::uint64_t> out(n);
  if (order.empty()) {
    out = t.data;
    return out;
  }
  const std::vector<std::size_t> src = strides_of(t.dims);
  std::vector<int> dims(order.size());
  for (std::size_t k = 0; k < order.size(); ++k) dims[k] = t.dims[order[k]];
  std::vector<int> idx(order.size(), 0);
  for (std::size_t lin = 0; lin < n; ++lin) {
    std::size_t s = 0;
    for (std::size_t k = 0; k < order.size(); ++k) s += static_cast<std::size_t>(idx[k]) * src[order[k]];
    out[lin] = t.data[s];
    for (int k = static_cast<int>(order.size()) - 1; k >= 0; --k) {
      if (++idx[k] < dims[k]) break;
      idx[k] = 0;
    }
  }
  return out;
}

std::size_t result_size(const Tensor& a, const Tensor& b) {
  std::size_t s = 1;
  for (std::size_t i = 0; i < a.labels.size(); ++i)
    if (std::find(b.labels.begin(), b.labels.end(), a.labels[i]) == b.labels.end()) s *= a.dims[i];
  for (std::size_t j = 0; j < b.labels.size(); ++j)
    if (std::find(a.labels.begin(), a.labels.end(), b.labels[j]) == a.labels.end()) s *= b.dims[j];
  return s;
}

bool share(const Tensor& a, const Tensor& b) {
  for (int l : a.labels)
    if (std::find(b.labels.begin(), b.labels.end(), l) != b.labels.end()) return true;
  return false;
}

// Greedy pairwise contraction until one tensor remains.
Tensor reduce(const Fp& f, std::vector<Tensor> net) {
  if (net.empty()) return Tensor{{}, {}, {1 % f.p}};
  while (net.size() > 1) {
    std::size_t bi = 0, bj = 1, best = std::numeric_limits<std::size_t>::max();
    bool best_shared = false;
    for (std::size_t i = 0; i < net.size(); ++i)
      for (std::size_t j = i + 1; j < net.size(); ++j) {
        const bool sh = share(net[i], net[j]);
        const std::size_t s = result_size(net[i], net[j]);
        // prefer pairs that share a label; among them the smallest result
        if ((sh && !best_shared) || (sh == best_shared && s < best)) {
          bi = i, bj = j, best = s, best_shared = sh;
        }
      }
    Tensor c = contract_pair(f, net[bi], net[bj]);
    net.erase(net.begin() + static_cast<std::ptrdiff_t>(bj));
    net[bi] = std::move(c);
  }
  return std::move(net[0]);
}

}  // namespace

Tensor contract_pair(const Fp& f, const Tensor& a, const Tensor& b) {
  std::vector<int> a_free, a_shared, b_free, b_shared;
  for (std::size_t i = 0; i < a.labels.size(); ++i) {
    auto it = std::find(b.labels.begin(), b.labels.end(), a.labels[i]);
    if (it == b.labels.end()) {
      a_free.push_back(static_cast<int>(i));
    } else {
      const int j = static_cast<int>(it - b.labels.begin());
      if (a.dims[i] != b.dims[j])
        throw std::invalid_argument("modp::contract_pair: label " + std::to_string(a.labels[i]) + " has two sizes");
      a_shared.push_back(static_cast<int>(i));
      b_shared.push_back(j);
    }
  }
  for (std::size_t j = 0; j < b.labels.size(); ++j)
    if (std::find(a.labels.begin(), a.labels.end(), b.labels[j]) == a.labels.end()) b_free.push_back(static_cast<int>(j));

  std::size_t m = 1, k = 1, n = 1;
  for (int i : a_free) m *= a.dims[i];
  for (int i : a_shared) k *= a.dims[i];
  for (int j : b_free) n *= b.dims[j];

  std::vector<int> a_order = a_free;
  a_order.insert(a_order.end(), a_shared.begin(), a_shared.end());
  std::vector<int> b_order = b_shared;
  b_order.insert(b_order.end(), b_free.begin(), b_free.end());
  const std::vector<std::uint64_t> A = permuted(a, a_order);  // m x k
  const std::vector<std::uint64_t> B = permuted(b, b_order);  // k x n

  Tensor c;
  for (int i : a_free) c.labels.push_back(a.labels[i]), c.dims.push_back(a.dims[i]);
  for (int j : b_free) c.labels.push_back(b.labels[j]), c.dims.push_back(b.dims[j]);
  c.data.assign(m * n, 0);
  // C = A B modulo p; raw products summed in 128 bits (p < 2^31: each < 2^62), one reduction per entry (a wide prime:
  // a reduction every lazy_terms() products)
  const std::size_t chunk = f.wide() ? f.lazy_terms() : k + 1;
  for (std::size_t r = 0; r < m; ++r) {
    const std::uint64_t* arow = A.data() + r * k;
    for (std::size_t col = 0; col < n; ++col) {
      std::uint64_t total = 0;
      for (std::size_t t0 = 0; t0 < k; t0 += chunk) {
        unsigned __int128 acc = 0;
        const std::size_t t1 = std::min(k, t0 + chunk);
        for (std::size_t t = t0; t < t1; ++t) {
          acc += static_cast<unsigned __int128>(arow[t]) * B[t * n + col];  // < 2^62 each for p < 2^31
        }
        total = f.add(total, f.reduce128(acc));
      }
      c.data[r * n + col] = total;
    }
  }
  return c;
}

std::uint64_t contract_all(const Fp& f, std::vector<Tensor> network) {
  Tensor t = reduce(f, std::move(network));
  if (!t.labels.empty()) throw std::invalid_argument("modp::contract_all: a label occurs only once");
  return t.data.empty() ? 0 : t.data[0];
}

Tensor contract_open(const Fp& f, std::vector<Tensor> network, const std::vector<int>& open) {
  Tensor t = reduce(f, std::move(network));
  if (t.labels.size() != open.size()) throw std::invalid_argument("modp::contract_open: the open labels differ");
  std::vector<int> order;
  for (int l : open) {
    auto it = std::find(t.labels.begin(), t.labels.end(), l);
    if (it == t.labels.end()) throw std::invalid_argument("modp::contract_open: an open label is missing");
    order.push_back(static_cast<int>(it - t.labels.begin()));
  }
  Tensor out;
  for (int k : order) out.labels.push_back(t.labels[k]), out.dims.push_back(t.dims[k]);
  out.data = permuted(t, order);
  return out;
}

}  // namespace mqm::modp
