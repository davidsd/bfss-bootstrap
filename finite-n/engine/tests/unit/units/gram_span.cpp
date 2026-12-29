// gram_span ROWS_PAYLOAD GRAM_PAYLOAD: do the Gram entries <O_i^dagger O_j> -- products of the known units -- span every
// sector's keys? Per sector (the rows payload's coordinates: the sectors in key order with their key counts) the rank
// modulo a prime of the Gram entries' key vectors (every entry lies in one sector), against the sector's key count. An
// experiment (2026-10-08; the operators are known, so their products can stand in for random draws): keys drawn from
// unit products instead of the families' random draws would cover exactly the moments the Gram uses.
#include <algorithm>
#include <cctype>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iterator>
#include <map>
#include <sstream>
#include <string>
#include <tuple>
#include <vector>

#include "plan/payload.h"

using namespace mqm;

namespace {
constexpr std::uint64_t kP = 4611686018427387847ull;  // a prime below 2^62
std::uint64_t mulmod(std::uint64_t a, std::uint64_t b) { return static_cast<std::uint64_t>((static_cast<unsigned __int128>(a) * b) % kP); }
std::uint64_t powmod(std::uint64_t a, std::uint64_t e) {
  std::uint64_t r = 1;
  for (; e; e >>= 1, a = mulmod(a, a))
    if (e & 1) r = mulmod(r, a);
  return r;
}
std::uint64_t inv(std::uint64_t a) { return powmod(a, kP - 2); }
// a decimal integer modulo kP (any length, sign allowed)
std::uint64_t int_mod(const std::string& s) {
  bool neg = false;
  std::uint64_t r = 0;
  for (const char c : s) {
    if (c == '-') neg = true;
    else if (c >= '0' && c <= '9') r = (mulmod(r, 10) + static_cast<std::uint64_t>(c - '0')) % kP;
  }
  return neg && r ? kP - r : r;
}
std::uint64_t rational_mod(const std::string& v) {
  const std::size_t slash = v.find('/');
  if (slash == std::string::npos) return int_mod(v);
  return mulmod(int_mod(v.substr(0, slash)), inv(int_mod(v.substr(slash + 1))));
}
std::vector<std::byte> read_bytes(const char* path) {
  std::ifstream in(path, std::ios::binary);
  const std::vector<char> b((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
  std::vector<std::byte> out(b.size());
  for (std::size_t i = 0; i < b.size(); ++i) out[i] = static_cast<std::byte>(b[i]);
  return out;
}
std::vector<std::string> split(const std::string& s, char sep) {
  std::vector<std::string> f;
  std::size_t a = 0;
  for (std::size_t e; (e = s.find(sep, a)) != std::string::npos; a = e + 1) f.push_back(s.substr(a, e - a));
  f.push_back(s.substr(a));
  return f;
}
}  // namespace

int main(int argc, char** argv) {
  if (argc < 3) {
    std::fprintf(stderr, "usage: gram_span ROWS_PAYLOAD GRAM_PAYLOAD\n");
    return 2;
  }
  const std::vector<std::byte> rows = read_bytes(argv[1]), gram = read_bytes(argv[2]);
  // the sectors in key order: label and key count
  std::vector<std::string> label;
  std::vector<std::int64_t> first;  // the sector's first key
  std::int64_t K = 0;
  {
    std::istringstream in(plan::get_section(rows, "coordinates", "gram_span"));
    std::string line;
    while (std::getline(in, line)) {
      const std::vector<std::string> f = split(line, '\t');
      if (f.size() < 2 || f[1].empty() || !std::isdigit(static_cast<unsigned char>(f[1][0]))) continue;
      label.push_back(f[0]);
      if (std::getenv("MQM_SPAN_KINDS")) std::printf("sector %s: %s keys, %s\n", f[0].c_str(), f[1].c_str(), f.size() > 2 ? f[2].c_str() : "?");
      first.push_back(K);
      K += std::stoll(f[1]);
    }
  }
  first.push_back(K);
  const auto sector_of = [&](std::int64_t k) {
    return static_cast<std::size_t>(std::upper_bound(first.begin(), first.end(), k) - first.begin()) - 1;
  };
  // the entries, grouped by (sdpblock, row, col)
  std::map<std::tuple<long, long, long>, std::vector<std::pair<std::int64_t, std::uint64_t>>> entry;
  {
    std::istringstream in(plan::get_section(gram, "entries", "gram_span"));
    std::string line;
    std::getline(in, line);  // the header
    while (std::getline(in, line)) {
      const std::vector<std::string> f = split(line, '\t');
      if (f.size() < 5) continue;
      if (f[4].find('i') != std::string::npos) continue;  // (SU(2): real; complex entries left out of this experiment)
      entry[{std::stol(f[0]), std::stol(f[1]), std::stol(f[2])}].emplace_back(std::stoll(f[3]), rational_mod(f[4]));
    }
  }
  // per sector: the echelon of its entries' vectors (dense over the sector's keys)
  std::vector<std::vector<std::vector<std::uint64_t>>> basis(label.size());
  std::vector<std::vector<std::int64_t>> pivot(label.size());
  std::vector<std::int64_t> landed(label.size(), 0);
  std::int64_t mixed = 0;
  // a sector's weight from its label (letters X:2, Pi:4, psi:3 as in bfss.model): an entry's leading part is its terms in
  // the heaviest sector it touches -- the product's own content; reordering psi and Pi adds lighter contractions
  std::vector<int> weight(label.size(), 0);
  for (std::size_t s = 0; s < label.size(); ++s)
    for (const std::string& part : split(label[s], ',')) {
      const std::size_t colon = part.find(':');
      if (colon == std::string::npos) continue;
      const std::string letter = part.substr(0, colon);
      const int n = std::stoi(part.substr(colon + 1));
      weight[s] += n * (letter == "X" ? 2 : letter == "Pi" ? 4 : letter == "psi" ? 3 : 0);
    }
  for (const auto& [where, terms] : entry) {
    std::size_t s = sector_of(terms.front().first);
    bool one = true;
    for (const auto& t : terms) {
      const std::size_t u = sector_of(t.first);
      if (u != s) one = false;
      if (weight[u] > weight[s]) s = u;
    }
    if (!one) ++mixed;
    ++landed[s];
    const std::int64_t n = first[s + 1] - first[s];
    if (static_cast<std::int64_t>(basis[s].size()) == n) continue;  // full already
    std::vector<std::uint64_t> v(static_cast<std::size_t>(n), 0);
    for (const auto& [k, x] : terms)
      if (sector_of(k) == s) v[static_cast<std::size_t>(k - first[s])] = (v[static_cast<std::size_t>(k - first[s])] + x) % kP;
    for (std::size_t b = 0; b < basis[s].size(); ++b) {
      const std::uint64_t c = v[static_cast<std::size_t>(pivot[s][b])];
      if (!c) continue;
      for (std::int64_t j = 0; j < n; ++j)
        if (basis[s][b][static_cast<std::size_t>(j)]) v[static_cast<std::size_t>(j)] = (v[static_cast<std::size_t>(j)] + kP - mulmod(c, basis[s][b][static_cast<std::size_t>(j)])) % kP;
    }
    std::int64_t p = -1;
    for (std::int64_t j = 0; j < n && p < 0; ++j)
      if (v[static_cast<std::size_t>(j)]) p = j;
    if (p < 0) continue;
    const std::uint64_t iv = inv(v[static_cast<std::size_t>(p)]);
    for (auto& x : v) x = mulmod(x, iv);
    basis[s].push_back(std::move(v));
    pivot[s].push_back(p);
  }
  std::int64_t full = 0, partial = 0, none = 0, keys_spanned = 0;
  for (std::size_t s = 0; s < label.size(); ++s) {
    const std::int64_t n = first[s + 1] - first[s], r = static_cast<std::int64_t>(basis[s].size());
    keys_spanned += r;
    if (r == n) ++full;
    else if (r == 0) ++none;
    else ++partial;
    if (r != n) std::printf("  %s: %lld keys, %lld entries land, rank %lld\n", label[s].c_str(), static_cast<long long>(n),
                            static_cast<long long>(landed[s]), static_cast<long long>(r));
  }
  std::printf("%zu sectors, %lld keys: products span %lld keys; %lld sectors fully, %lld partly, %lld not at all; %zu entries (%lld across sectors)\n",
              label.size(), static_cast<long long>(K), static_cast<long long>(keys_spanned), static_cast<long long>(full),
              static_cast<long long>(partial), static_cast<long long>(none), entry.size(), static_cast<long long>(mixed));
  return 0;
}
