#include "steps/keys/keys_step.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iterator>
#include <map>
#include <stdexcept>
#include <sstream>
#include <string>
#include <thread>
#include <numeric>
#include <fcntl.h>
#include <unistd.h>

#include "group/group.h"
#include "plan/payload.h"
#include "plan/plan.h"
#include "plan/factored.h"
#include "plan/monomials.h"
#include "plan/symmetries.h"
#include "tensor/modp.h"
#include "tensor/modp_graded.h"
#include "tensor/modp_primitives.h"

namespace mqm::steps::keys {
namespace {

using modp::Fp;
using modp::Rng;
using modp::Tensor;
using plan::SectorKeys;

struct SectorRow {
  std::string label;
  std::vector<int> counts;
  std::int64_t characters = 0;
};

// ---- the per-sector cache (Input::cache_dir): a SectorKeys as little-endian u64 fields, length-prefixed
void put_u64(std::string& o, std::uint64_t v) {
  for (int i = 0; i < 8; ++i) o.push_back(static_cast<char>((v >> (8 * i)) & 0xff));
}
void put_i64(std::string& o, std::int64_t v) { put_u64(o, static_cast<std::uint64_t>(v)); }
std::uint64_t get_u64(const std::string& s, std::size_t& at) {
  if (at + 8 > s.size()) throw std::runtime_error("keys: a truncated cache entry");
  std::uint64_t v = 0;
  for (int i = 0; i < 8; ++i) v |= static_cast<std::uint64_t>(static_cast<unsigned char>(s[at + static_cast<std::size_t>(i)])) << (8 * i);
  at += 8;
  return v;
}
std::int64_t get_i64(const std::string& s, std::size_t& at) { return static_cast<std::int64_t>(get_u64(s, at)); }
const std::string kEntryMagic = "MQMKEYS1";
std::string encode_sector(const SectorKeys& k) {
  std::string o = kEntryMagic;
  put_u64(o, k.label.size());
  o += k.label;
  put_u64(o, k.counts.size());
  for (const int c : k.counts) put_i64(o, c);
  put_i64(o, k.characters);
  put_u64(o, k.members.size());
  for (const std::uint64_t m : k.members) put_u64(o, m);
  put_i64(o, k.candidates);
  put_i64(o, k.points);
  std::uint64_t secs = 0;
  std::memcpy(&secs, &k.seconds, sizeof secs);
  put_u64(o, secs);
  put_u64(o, k.values.size());
  for (const auto& col : k.values) {
    put_u64(o, col.size());
    for (const std::uint64_t v : col) put_u64(o, v);
  }
  put_i64(o, k.method);
  put_u64(o, k.pivots.size());
  for (const auto& pv : k.pivots) {
    put_u64(o, pv.size());
    for (const auto& l : pv) {
      put_u64(o, l.size());
      for (const int c : l) put_i64(o, c);
    }
  }
  put_u64(o, k.pivot_points.size());
  for (const int p : k.pivot_points) put_i64(o, p);
  put_i64(o, k.grid_a);
  put_u64(o, k.grid_seed);
  return o;
}
SectorKeys decode_sector(const std::string& s) {
  if (s.compare(0, kEntryMagic.size(), kEntryMagic) != 0) throw std::runtime_error("keys: a cache entry of another format");
  std::size_t at = kEntryMagic.size();
  SectorKeys k;
  const std::size_t nl = get_u64(s, at);
  if (at + nl > s.size()) throw std::runtime_error("keys: a truncated cache entry");
  k.label = s.substr(at, nl), at += nl;
  k.counts.resize(get_u64(s, at));
  for (int& c : k.counts) c = static_cast<int>(get_i64(s, at));
  k.characters = get_i64(s, at);
  k.members.resize(get_u64(s, at));
  for (std::uint64_t& m : k.members) m = get_u64(s, at);
  k.candidates = get_i64(s, at);
  k.points = get_i64(s, at);
  const std::uint64_t secs = get_u64(s, at);
  std::memcpy(&k.seconds, &secs, sizeof secs);
  k.values.resize(get_u64(s, at));
  for (auto& col : k.values) {
    col.resize(get_u64(s, at));
    for (std::uint64_t& v : col) v = get_u64(s, at);
  }
  k.method = static_cast<int>(get_i64(s, at));
  k.pivots.resize(get_u64(s, at));
  for (auto& pv : k.pivots) {
    pv.resize(get_u64(s, at));
    for (auto& l : pv) {
      l.resize(get_u64(s, at));
      for (int& c : l) c = static_cast<int>(get_i64(s, at));
    }
  }
  k.pivot_points.resize(get_u64(s, at));
  for (int& p : k.pivot_points) p = static_cast<int>(get_i64(s, at));
  k.grid_a = static_cast<int>(get_i64(s, at));
  k.grid_seed = get_u64(s, at);
  if (at != s.size()) throw std::runtime_error("keys: a cache entry with trailing bytes");
  return k;
}
std::uint64_t fnv64(const std::string& s) {
  std::uint64_t h = 1469598103934665603ull;
  for (const char x : s) h = (h ^ static_cast<unsigned char>(x)) * 1099511628211ull;
  return h;
}
bool read_whole(const std::string& path, std::string& out) {
  std::ifstream in(path, std::ios::binary);
  if (!in) return false;
  out.assign(std::istreambuf_iterator<char>(in), std::istreambuf_iterator<char>());
  return true;
}
void write_whole(const std::string& path, const std::string& data) {  // whole or not at all (rename)
  {
    std::ofstream o(path + ".tmp", std::ios::binary);
    o.write(data.data(), static_cast<std::streamsize>(data.size()));
  }
  std::rename((path + ".tmp").c_str(), path.c_str());
}

std::vector<SectorRow> read_sectors(const std::vector<std::byte>& payload) {
  std::istringstream in(plan::get_section(payload, "sectors", "keys: characters payload"));
  std::string line;
  std::getline(in, line);  // header
  std::vector<SectorRow> out;
  while (std::getline(in, line)) {
    if (line.empty()) continue;
    std::vector<std::string> f;
    std::size_t s = 0;
    for (std::size_t e; (e = line.find('\t', s)) != std::string::npos; s = e + 1) f.push_back(line.substr(s, e - s));
    f.push_back(line.substr(s));
    if (f.size() != 5) throw std::runtime_error("keys: malformed characters row: " + line);
    SectorRow r;
    r.label = f[0];
    std::size_t a = 0;
    for (std::size_t e; (e = f[1].find(',', a)) != std::string::npos; a = e + 1) r.counts.push_back(std::stoi(f[1].substr(a, e - a)));
    r.counts.push_back(std::stoi(f[1].substr(a)));
    r.characters = std::stoll(f[4]);  // the sector's keys: its invariants even under every applied symmetry
    out.push_back(std::move(r));
  }
  return out;
}

SectorKeys certify_sector(const Fp& f, const plan::Plan& plan, const SectorRow& row, std::uint64_t seed,
                          bool graded, int threads, const std::vector<plan::LetterAction>* symmetry,
                          const std::string& method) {
  const auto t0 = std::chrono::steady_clock::now();
  SectorKeys out;
  out.label = row.label;
  out.counts = row.counts;
  out.characters = row.characters;
  try {
    // Each sector is read where its networks are cheapest (docs/KEYS.md "Probes"): monomial pivots (with dense points
    // where they stall) when they finish within half the dense method's expected time, else random points
    // (plan::certify_basis_auto; deterministic work counts, so nothing depends on the machine or the threads).
    if (method != "auto" && method != "points" && method != "pivots" && method != "grid")
      throw std::invalid_argument("keys: unknown method " + method);
    // A grid of product draws (plan/factored.h) only when asked for: its probes serve later steps, but the keys pay for
    // them, and a bosonic monomial of many equal letters has hundreds of millions of arrangements (measured 2026-10-06
    // against the committed keys, auto trying a grid first: SU(2) L10 1.19 s vs 0.92 s, SU(3) L10 86.4 s vs 29.8 s,
    // SU(2) L12 past the 6 GiB cap vs 0.68 GB). Later steps choose their own probes.
    plan::GridCertificate g;
    if (graded && row.characters > 0 && method == "grid")
      g = plan::certify_basis_grid(f, plan, row.counts, row.characters, seed, threads, symmetry, true, seed);
    if (static_cast<std::int64_t>(g.basis.members.size()) == row.characters && row.characters > 0) {
      // (a sector with nothing to factor, or whose grid stalls, takes the auto policy below, as the rows step does)
      out.method = 1;
      out.grid_a = g.a;
      out.grid_seed = seed;
      out.members = std::move(g.basis.members);
      out.values = std::move(g.matrix);
      out.candidates = g.basis.candidates;
      out.points = static_cast<std::int64_t>(g.probe_pivots.size() + g.probe_points.size());
      for (const plan::Monomial& q : g.probe_pivots) out.pivots.push_back(q.comps);
      out.pivot_points = g.probe_points;
      out.seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
      return out;
    }
    plan::AutoBasis a;
    if (graded && row.characters > 0 && method == "pivots") {
      a.certificate = plan::certify_basis_pivots(f, plan, row.counts, row.characters, seed, threads, -1, -1, symmetry);
      a.pivots = true;
    } else if (graded && row.characters > 0 && (method == "auto" || method == "grid")) {
      a = plan::certify_basis_auto(f, plan, row.counts, row.characters, seed, threads, symmetry);
    } else {
      a.basis = plan::certify_basis(f, plan, row.counts, row.characters, seed, threads, graded, symmetry);
    }
    if (a.pivots) {
      plan::PivotCertificate& p = a.certificate;
      out.method = 1;
      out.members = std::move(p.basis.members);
      out.values = std::move(p.matrix);
      out.candidates = p.basis.candidates;
      out.points = static_cast<std::int64_t>(p.pivots.size() + p.points.size());  // every probe: monomials, then points
      for (const plan::Monomial& q : p.pivots) out.pivots.push_back(q.comps);
      out.pivot_points = p.points;
    } else {
      out.members = std::move(a.basis.members);
      out.values = std::move(a.basis.values);
      out.candidates = a.basis.candidates;
      out.points = a.basis.points;
    }
  } catch (const std::runtime_error& e) {
    throw std::runtime_error("keys: sector " + row.label + ": " + e.what());
  }
  out.seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
  return out;
}

}  // namespace

Output run(const Input& in) {
  const plan::Plan plan = plan::decode(in.plan_payload);
  const std::vector<SectorRow> rows = read_sectors(in.characters_payload);
  const Fp f = modp::make_field();
  // The planner's bases are cached on first use: build every one the families can touch before any thread starts.
  for (const group::GroupFactor& g : plan.factors) {
    const exact::Rational zero(0);
    if (g.type == group::GroupType::spin || g.type == group::GroupType::so)
      modp::metric(f, g, group::RepKind::vector, zero, 0, 1);
    if (g.type == group::GroupType::spin) {
      modp::metric(f, g, group::RepKind::spinor, zero, 0, 1);
      modp::gamma(f, g.n, 0, 1, 2);
    }
    if (g.type == group::GroupType::su || g.type == group::GroupType::u) {
      modp::metric(f, g, group::RepKind::adjoint, zero, 0, 1);
      modp::metric(f, g, group::RepKind::fundamental, zero, 0, 1);
      modp::adjoint_in_defining(f, g, 0, 1, 2);
    }
  }
  for (const auto& letter : plan.letters)
    for (const auto& part : letter.rep.parts)
      if (part.kind != group::RepKind::charge) modp::metric(f, plan.factors[part.factor], part.kind, part.charge, 0, 1);
  // A charge conjugation that the characters step counted (SU(n >= 3)): every sector's keys are its C-even invariants
  std::vector<plan::LetterAction> twisted;
  if (const plan::PlanSymmetry* s = plan::twisted_symmetry(plan)) twisted = plan::twisted_actions(plan, *s);
  Output out;
  out.prime = f.p;
  std::string keys = "label\tcharacters\tcandidates\tpoints\tseconds\tmembers\n";
  std::string gate = "quantity\tkind\tvalue\n";
  // the plan's identity without its level (Input::cache_dir): model, state, symmetry mode, factors, restrictions, letters,
  // symmetries -- what a sector's certification reads besides its own row
  std::string ident;
  if (!in.cache_dir.empty()) {
    ident = plan.model_name + '|' + plan.state + '|' + (plan.mode == plan::SymmetryMode::old ? "old" : "all");
    for (const char* sec : {"factors", "restrictions", "letters", "symmetries"}) ident += '|' + plan::get_section(in.plan_payload, sec, "keys");
  }
  static const bool progress = std::getenv("MQM_PROGRESS") != nullptr;  // a line per sector, for following long runs
  // 2026-11-25: MQM_KEYS_FILL=forward|reverse|largest fills the item cache only (the caller stops after the keys,
  // no payload): the sectors in that order, each skipped when cached or claimed by another process (<entry>.claim,
  // O_EXCL), so several processes (one per CPU package, or hosts sharing the cache) split a level's sectors between them;
  // the normal run then reads them all. A claim left by a killed process is removed by hand (the normal run ignores it).
  const char* fill_env = in.cache_dir.empty() ? nullptr : std::getenv("MQM_KEYS_FILL");
  std::vector<std::size_t> order(rows.size());
  std::iota(order.begin(), order.end(), std::size_t{0});
  if (fill_env && std::string(fill_env) == "reverse") std::reverse(order.begin(), order.end());
  // "largest": the sectors with the most keys first (several fillers on one cache then share the level as a queue,
  // longest jobs first)
  if (fill_env && std::string(fill_env) == "largest")
    std::stable_sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) { return rows[a].characters > rows[b].characters; });
  if (progress) {
    std::string t;
    for (const SectorRow& r : rows) t += ' ' + r.label + '=' + std::to_string(r.characters);
    std::fprintf(stderr, "keys: %zu sectors (label=keys):%s%s\n", rows.size(), t.c_str(),
                 fill_env ? (std::string("; fill only, ") + fill_env).c_str() : "");
  }
  // 2026-11-30: MQM_KEYS_METHOD_FOR="label=method;label=method" reads the named sectors by that method
  // (their item-cache entries are keyed by it), every other sector by in.method. SU(4) L10's X:7,psi:2 under auto kept
  // 152 monomial pivots and finished with 903 dense points (the step budget); the rows step then contracts every
  // member's whole network at every point (14,000 s a grid term against 12-24 s at the monomial-read sectors).
  std::map<std::string, std::string> method_for;
  if (const char* mf = std::getenv("MQM_KEYS_METHOD_FOR")) {
    std::string spec = mf;
    for (std::size_t at = 0; at <= spec.size();) {
      std::size_t end = spec.find(';', at);
      if (end == std::string::npos) end = spec.size();
      const std::string item = spec.substr(at, end - at);
      const std::size_t eq = item.rfind('=');
      if (eq != std::string::npos && eq > 0) method_for[item.substr(0, eq)] = item.substr(eq + 1);
      at = end + 1;
    }
  }
  for (const std::size_t oi : order) {
    const SectorRow& row = rows[oi];
    const auto mfi = method_for.find(row.label);
    const std::string method = mfi != method_for.end() ? mfi->second : in.method;
    if (mfi != method_for.end() && progress)
      std::fprintf(stderr, "keys: sector %s read by method %s (MQM_KEYS_METHOD_FOR)\n", row.label.c_str(), method.c_str());
    SectorKeys s;
    const std::uint64_t sseed = plan::sector_seed(in.seed, row.label);
    std::string path;
    bool cached = false;
    if (!in.cache_dir.empty()) {
      std::string k = ident + '|' + row.label + '|' + std::to_string(row.characters) + '|' + std::to_string(sseed) + '|' + method + '|' +
                      (twisted.empty() ? '0' : '1') + (in.permutation_sum ? '1' : '0');
      for (const int c : row.counts) k += ',' + std::to_string(c);
      char hex[17];
      std::snprintf(hex, sizeof hex, "%016llx", static_cast<unsigned long long>(fnv64(k)));
      path = in.cache_dir + "/keys_" + hex + ".bin";
      std::string bytes;
      if (read_whole(path, bytes)) {
        s = decode_sector(bytes);
        cached = s.label == row.label;  // a colliding entry of another sector is recomputed (and overwritten)
      }
    }
    if (fill_env) {
      if (cached) continue;
      // MQM_KEYS_SECTORS="label;label;..." (fill mode): only these sectors (a benchmark of single sectors)
      if (const char* only = std::getenv("MQM_KEYS_SECTORS")) {
        const std::string list = std::string(";") + only + ";";
        if (list.find(";" + row.label + ";") == std::string::npos) continue;
      }
      const std::string claim = path + ".claim";
      const int fd = ::open(claim.c_str(), O_CREAT | O_EXCL | O_WRONLY, 0644);
      if (fd < 0) {
        if (progress) std::fprintf(stderr, "keys: fill: sector %zu (%s) claimed elsewhere, skipped\n", oi + 1, row.label.c_str());
        continue;
      }
      char host[256] = {0};
      ::gethostname(host, sizeof host - 1);
      const std::string who = std::string(host) + ' ' + std::to_string(::getpid()) + '\n';
      if (::write(fd, who.data(), who.size()) < 0) {}
      ::close(fd);
      // 2026-12-04, n51: MQM_KEYS_CKPT=1 checkpoints a sector read by pivots (no round limit, no budget) to
      // <entry>.ckpt every MQM_KEYS_CKPT_SECONDS (3600) and resumes from that file when it is there (plan::
      // pivot_checkpoint_path: the same result as a search never stopped). Removed once the entry is written; a failed
      // search keeps it. The claim is this process's as before (a resumed sector is claimed afresh).
      static const bool checkpoints = std::getenv("MQM_KEYS_CKPT") != nullptr;
      if (checkpoints) plan::pivot_checkpoint_path() = path + ".ckpt";
      try {
        s = certify_sector(f, plan, row, sseed, !in.permutation_sum, in.threads, twisted.empty() ? nullptr : &twisted, method);
      } catch (...) {
        plan::pivot_checkpoint_path().clear();
        std::remove(claim.c_str());
        throw;
      }
      plan::pivot_checkpoint_path().clear();
      write_whole(path, encode_sector(s));
      if (checkpoints) std::remove((path + ".ckpt").c_str());
      std::remove(claim.c_str());
      if (progress)
        std::fprintf(stderr, "keys: fill: sector %zu of %zu, %s: rank %lld, %s, %lld draws, %.1f s\n", oi + 1, rows.size(),
                     s.label.c_str(), static_cast<long long>(s.characters), s.method == 1 ? "pivots" : "points",
                     static_cast<long long>(s.candidates), s.seconds);
      modp::release_free_memory();
      continue;
    }
    if (!cached) {
      try {
        s = certify_sector(f, plan, row, sseed, !in.permutation_sum, in.threads, twisted.empty() ? nullptr : &twisted, method);
      } catch (const std::invalid_argument& e) {
        throw NotImplemented(std::string("keys: sector ") + row.label + ": " + e.what());
      }
      if (!path.empty()) write_whole(path, encode_sector(s));
    } else {
      ++out.sectors_cached;
    }
    if (progress)
      std::fprintf(stderr, "keys: sector %zu of %zu, %s: rank %lld, %s, %lld draws, %.1f s\n", out.sectors.size() + 1,
                   rows.size(), s.label.c_str(), static_cast<long long>(s.characters),
                   cached ? "cached" : s.method == 1 ? "pivots" : "points", static_cast<long long>(s.candidates), s.seconds);
    std::string m;
    for (std::size_t k = 0; k < s.members.size(); ++k) {
      if (k) m += ',';
      m += std::to_string(s.members[k]);
    }
    keys += s.label + '\t' + std::to_string(s.characters) + '\t' + std::to_string(s.candidates) + '\t' +
            std::to_string(s.points) + '\t' + std::to_string(s.seconds) + '\t' + m + '\n';
    gate += "keys@" + s.label + "\texact\t" + std::to_string(s.members.size()) + '\n';
    modp::release_free_memory();  // a sector's transient intermediates are not kept for the next
    out.sectors.push_back(std::move(s));
  }
  plan::put_section(out.payload, "field",
                    "key\tvalue\nprime\t" + std::to_string(f.p) + "\nseed\t" + std::to_string(in.seed) + '\n');
  plan::put_section(out.payload, "keys", keys);
  // E per sector (docs/FILE_FORMATS.md §11.5): member by member, its values at the points, u64 little-endian
  std::string values;
  for (const SectorKeys& s : out.sectors)
    for (const auto& col : s.values)
      for (std::uint64_t v : col)
        for (int i = 0; i < 8; ++i) values.push_back(static_cast<char>((v >> (8 * i)) & 0xff));
  plan::put_section(out.payload, "values", values);
  // how each sector is read: random points, or monomial pivots (per letter its components joined by `.`, letters by
  // `/`, pivots by `,`)
  std::string pivots = "label\tmethod\tpivots\tpoints\n";
  for (const SectorKeys& s : out.sectors) {
    std::string list;
    for (std::size_t q = 0; q < s.pivots.size(); ++q) {
      if (q) list += ',';
      for (std::size_t L = 0; L < s.pivots[q].size(); ++L) {
        if (L) list += '/';
        for (std::size_t k = 0; k < s.pivots[q][L].size(); ++k) {
          if (k) list += '.';
          list += std::to_string(s.pivots[q][L][k]);
        }
      }
    }
    std::string pts;
    for (std::size_t q = 0; q < s.pivot_points.size(); ++q) {
      if (q) pts += ',';
      pts += std::to_string(s.pivot_points[q]);
    }
    pivots += s.label + '\t' + (s.method == 1 ? "pivots" : "points") + '\t' + list + '\t' + pts + '\n';
  }
  plan::put_section(out.payload, "pivots", pivots);
  std::string grids = "label\tfactor\tseed\n";
  for (const SectorKeys& s : out.sectors)
    if (s.grid_a >= 0) grids += s.label + '\t' + std::to_string(s.grid_a) + '\t' + std::to_string(s.grid_seed) + '\n';
  plan::put_section(out.payload, "grids", grids);
  plan::put_section(out.payload, "rows", gate);
  return out;
}

}  // namespace mqm::steps::keys
