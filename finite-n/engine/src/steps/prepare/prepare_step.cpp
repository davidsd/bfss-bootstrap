#include "steps/prepare/prepare_step.h"

#include <flint/fmpq.h>
#include <flint/fmpz.h>

#include <algorithm>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <map>
#include <sstream>
#include <stdexcept>

#include "exact/rational.h"
#include "model/parse.h"
#include "plan/moments.h"
#include "plan/operators.h"
#include "plan/payload.h"
#include "plan/plan.h"
#include "plan/sectors.h"
#include "plan/symmetries.h"
#include "plan/valley.h"
#include "tensor/modp.h"

namespace mqm::steps::prepare {
namespace {

std::vector<std::string> split(const std::string& s, char sep) {
  std::vector<std::string> out;
  std::size_t at = 0;
  for (;;) {
    const std::size_t k = s.find(sep, at);
    out.push_back(s.substr(at, k == std::string::npos ? std::string::npos : k - at));
    if (k == std::string::npos) return out;
    at = k + 1;
  }
}

// x mod (p_0 ... p_{n-1}) from residues by CRT, then the rational of smallest height with that residue (false when none
// is small enough)
bool reconstruct(const std::vector<std::uint64_t>& res, const std::vector<std::uint64_t>& primes, std::size_t n,
                 exact::Rational& out) {
  fmpz_t x, y, M;
  fmpz_init(x), fmpz_init(y), fmpz_init(M);
  fmpz_set_ui(x, res[0]);
  fmpz_set_ui(M, primes[0]);
  for (std::size_t k = 1; k < n; ++k) {
    fmpz_CRT_ui(y, x, M, res[k], primes[k], 0);
    fmpz_swap(x, y);
    fmpz_mul_ui(M, M, primes[k]);
  }
  const bool ok = fmpq_reconstruct_fmpz(out.get(), x, M) != 0;
  fmpz_clear(x), fmpz_clear(y), fmpz_clear(M);
  return ok;
}

std::int64_t lines_of(const std::string& section) {  // data lines (the header excluded)
  const std::int64_t n = static_cast<std::int64_t>(std::count(section.begin(), section.end(), '\n'));
  return n > 0 ? n - 1 : 0;
}

}  // namespace

Output run(const Input& in) {
  Output out;
  const plan::Plan pl = plan::decode(in.plan_payload);
  const plan::KeysRecord rec = plan::read_keys(in.keys_payload, pl);
  const std::string what = "prepare: the rows payload";
  const std::string coords = plan::get_section(in.rows_payload, "coordinates", what);
  std::vector<int> reduced;  // per sector in keys order, its keys
  std::vector<std::string> sector_labels;  // per sector in keys order (TEMP valley filter below)
  // the keys and the unit moment, from the coordinates (one line per sector in keys order; the keys column when the
  // header has one, else monomials plus points)
  {
    std::istringstream cs(coords);
    std::string line;
    std::getline(cs, line);
    const std::size_t b = line.rfind("label\tkeys\t", 0) == 0 ? 1 : 0;
    const auto count = [](const std::string& s) {
      return s.empty() ? std::int64_t{0} : static_cast<std::int64_t>(std::count(s.begin(), s.end(), ',') + 1);
    };
    std::int64_t offset = 0;
    while (std::getline(cs, line)) {
      if (line.empty()) continue;
      const auto fl = split(line, '\t');
      if (fl.size() < 4 + b) throw std::runtime_error(what + ": a malformed coordinates line");
      const std::int64_t nk = b ? std::stoll(fl[1]) : count(fl[2 + b]) + count(fl[3 + b]);
      if (fl[0].empty() && nk == 1) out.unit_key = offset;
      offset += nk;
      reduced.push_back(static_cast<int>(nk));
      sector_labels.push_back(fl[0]);
    }
    out.variables = offset;
  }
  // the keys with imaginary moments (plan::imaginary_keys) read as i times real ones, as in the rows step's rows: their
  // coefficients in the Gram entries and the observables times i
  const std::vector<char> imag = plan::imaginary_keys(pl, rec, reduced);
  const auto imaginary = [&](std::int64_t k) { return k >= 0 && static_cast<std::size_t>(k) < imag.size() && imag[static_cast<std::size_t>(k)]; };
  if (out.unit_key < 0) throw std::runtime_error("prepare: no unit moment among the keys");
  const std::string exact_rows = plan::get_section(in.rows_payload, "exact", what);
  {
    std::int64_t top = -1;
    std::istringstream es(exact_rows);
    std::string line;
    std::getline(es, line);
    while (std::getline(es, line))
      if (!line.empty()) top = std::max(top, static_cast<std::int64_t>(std::stoll(line.substr(0, line.find('\t')))));
    out.equalities = top + 1 + 1;  // the rows, then <1> = 1
  }
  std::string blocks = plan::get_section(in.gram_payload, "blocks", "prepare: the gram payload");
  {
    std::istringstream bs(blocks);
    std::string line;
    std::getline(bs, line);
    while (std::getline(bs, line)) {
      if (line.empty()) continue;
      const auto fl = split(line, '\t');
      if (fl.size() < 7) throw std::runtime_error("prepare: a malformed gram block line");
      const std::int64_t n = std::stoll(fl[5]);
      ++out.blocks;
      out.largest = std::max(out.largest, n);
      out.sum_cubes += static_cast<double>(n) * static_cast<double>(n) * static_cast<double>(n);
    }
  }
  std::string entries = plan::get_section(in.gram_payload, "entries", "prepare: the gram payload");
  out.records = lines_of(entries);
  if (std::find(imag.begin(), imag.end(), 1) != imag.end()) {
    std::istringstream es(entries);
    std::string line, text;
    std::getline(es, line);
    text = line + '\n';
    while (std::getline(es, line)) {
      if (line.empty()) continue;
      const auto fl = split(line, '\t');
      if (fl.size() < 5) throw std::runtime_error("prepare: a malformed gram entry line");
      if (!imaginary(std::stoll(fl[3]))) {
        text += line + '\n';
        continue;
      }
      const exact::QI v = exact::QI::parse(fl[4]) * exact::QI::i();
      text += fl[0] + '\t' + fl[1] + '\t' + fl[2] + '\t' + fl[3] + '\t' + v.str() + '\n';
    }
    entries = std::move(text);
  }
  // TEMP valley filter (2026-11-23): with MQM_VALLEY=CUT2[,ROW2] every Gram block loses, greedily, the rows
  // that meet an entry on a key of valley growth 2g >= CUT2 (g = #X + #Pi/2; each round the row in most such entries),
  // until no kept entry has one. A principal submatrix, so a relaxation (the old engine's su2.islands.removal); the rows
  // step drops the relations on those keys (rows_step.cpp, same switch).
  // MQM_VALLEY_ROWS_ONLY=1 (test): no positivity row removed here
  if (const plan::ValleyCut valley = plan::valley_cut(); valley.cut2 > 0 && !std::getenv("MQM_VALLEY_ROWS_ONLY")) {
    const int cut2 = valley.cut2;
    const auto growth2 = [](const std::string& label) {
      int g = 0;
      for (const auto& tok : split(label, ',')) {
        const std::size_t c = tok.find(':');
        if (c == std::string::npos) continue;
        const std::string name = tok.substr(0, c);
        const int n = std::atoi(tok.c_str() + c + 1);
        if (name == "X") g += 2 * n;
        else if (name == "Pi") g += n;
      }
      return g;
    };
    std::vector<char> high(static_cast<std::size_t>(out.variables), 0);
    {
      std::int64_t off = 0;
      for (std::size_t s = 0; s < reduced.size(); ++s) {
        if (growth2(sector_labels[s]) >= cut2)
          for (std::int64_t k = off; k < off + reduced[s]; ++k) high[static_cast<std::size_t>(k)] = 1;
        off += reduced[s];
      }
    }
    // the blocks' lines and sizes
    std::istringstream bs(blocks);
    std::string bhead, line;
    std::getline(bs, bhead);
    std::vector<std::vector<std::string>> bl;
    while (std::getline(bs, line))
      if (!line.empty()) bl.push_back(split(line, '\t'));
    std::vector<std::int64_t> size(bl.size());
    for (std::size_t b = 0; b < bl.size(); ++b) size[b] = std::stoll(bl[b][5]);
    // the entries, and per block the bad (row, col) pairs
    std::istringstream es(entries);
    std::string ehead;
    std::getline(es, ehead);
    std::vector<std::vector<std::string>> el;
    while (std::getline(es, line))
      if (!line.empty()) el.push_back(split(line, '\t'));
    std::vector<std::vector<std::pair<std::int64_t, std::int64_t>>> bad(bl.size());
    for (const auto& f : el) {
      const std::int64_t k = std::stoll(f[3]);
      if (k >= 0 && static_cast<std::size_t>(k) < high.size() && high[static_cast<std::size_t>(k)])
        bad[static_cast<std::size_t>(std::stoll(f[0]))].emplace_back(std::stoll(f[1]), std::stoll(f[2]));
    }
    std::vector<std::vector<std::int64_t>> newidx(bl.size());
    std::int64_t dropped = 0, before = 0;
    for (std::size_t b = 0; b < bl.size(); ++b) {
      std::vector<char> gone(static_cast<std::size_t>(size[b]), 0);
      for (;;) {
        std::map<std::int64_t, std::int64_t> hits;
        for (const auto& [r, c] : bad[b])
          if (!gone[static_cast<std::size_t>(r)] && !gone[static_cast<std::size_t>(c)]) ++hits[r], ++hits[c];
        if (hits.empty()) break;
        std::int64_t best = hits.begin()->first;
        for (const auto& [r, h] : hits)
          if (h > hits[best]) best = r;
        gone[static_cast<std::size_t>(best)] = 1;
      }
      newidx[b].assign(static_cast<std::size_t>(size[b]), -1);
      std::int64_t n = 0;
      for (std::int64_t r = 0; r < size[b]; ++r)
        if (!gone[static_cast<std::size_t>(r)]) newidx[b][static_cast<std::size_t>(r)] = n++;
      before += size[b], dropped += size[b] - n;
      bl[b][5] = std::to_string(n);
      bl[b][6] = std::to_string(n);  // the row groups are not read past here: one group
    }
    std::string bt = bhead + '\n';
    out.largest = 0, out.sum_cubes = 0;
    for (const auto& f : bl) {
      for (std::size_t i = 0; i < f.size(); ++i) bt += (i ? "\t" : "") + f[i];
      bt += '\n';
      const double n = std::stod(f[5]);
      out.largest = std::max(out.largest, static_cast<std::int64_t>(n));
      out.sum_cubes += n * n * n;
    }
    blocks = std::move(bt);
    std::string et = ehead + '\n';
    std::int64_t kept = 0;
    for (const auto& f : el) {
      const std::size_t b = static_cast<std::size_t>(std::stoll(f[0]));
      const std::int64_t r = newidx[b][static_cast<std::size_t>(std::stoll(f[1]))], c = newidx[b][static_cast<std::size_t>(std::stoll(f[2]))];
      if (r < 0 || c < 0) continue;
      et += f[0] + '\t' + std::to_string(r) + '\t' + std::to_string(c);
      for (std::size_t i = 3; i < f.size(); ++i) et += '\t' + f[i];
      et += '\n';
      ++kept;
    }
    entries = std::move(et);
    out.records = kept;
    std::fprintf(stderr, "prepare: valley filter 2g >= %d: %lld of %lld Gram rows dropped, %lld of %zu entries kept\n", cut2,
                 static_cast<long long>(dropped), static_cast<long long>(before), static_cast<long long>(kept), el.size());
  }

  // every observable's key vector, exact: primes until each coefficient (a rational or i times one) is unchanged by one
  // more prime, as the Gram's
  const auto t0 = std::chrono::steady_clock::now();
  const model::Model mdl = model::parse_model(in.model_text, in.model_name + ".model", in.model_name);
  const model::ExpandedModel ex = model::expand(mdl, in.settings, 1);
  const std::vector<plan::SymmetryAction> actions = plan::nonscalar_actions(mdl, ex, pl);
  std::vector<std::string> names;
  for (const auto& o : mdl.observables) names.push_back(o.name);
  if (!in.objective.empty() && std::find(names.begin(), names.end(), in.objective) == names.end())
    throw std::runtime_error("prepare: no observable named " + in.objective);
  if (in.sense != "min" && in.sense != "max") throw std::runtime_error("prepare: the sense is min or max");
  struct Coef {
    std::vector<std::uint64_t> r;
    exact::QI value;
    bool settled = false, fin = false;
  };
  std::vector<std::map<std::int64_t, Coef>> acc(names.size());
  std::vector<modp::Fp> fs;
  std::vector<std::uint64_t> ps;
  const int threads = std::max(1, in.threads);
  for (std::size_t k = 0;; ++k) {
    if (k == 8) throw std::runtime_error("prepare: observables not final after 8 primes");
    fs.push_back(k == 0 ? modp::make_field() : modp::make_field(fs.back().p));
    ps.push_back(fs.back().p);
    const modp::Fp& f = fs.back();
    const plan::SectorReading S = plan::read_sectors(f, pl, rec, coords, actions, threads);
    // TEMP switch (local/d6-excited): MQM_PREPARE_OBJECTIVE_ONLY=1 values the objective alone (an observable that is not
    // invariant under the state's group never settles)
    static const bool objective_only = std::getenv("MQM_PREPARE_OBJECTIVE_ONLY") != nullptr;
    for (std::size_t o = 0; o < names.size(); ++o) {
      if (objective_only && names[o] != in.objective) continue;
      const std::vector<plan::CompiledTerm> terms =
          plan::weyl_expand(f, mdl, ex, pl, plan::compile_operator(f, mdl, ex, pl, names[o]));
      // an observable heavier than the level's moments has no key vector at this level: skipped, unless it is the
      // objective (bfss.model's x8, weight 16, below level 8)
      exact::Rational heaviest(0);
      for (const plan::CompiledTerm& t : terms) {
        exact::Rational w(0);
        for (const plan::LetterUse& u : t.letters) w += pl.letters[u.letter].weight;
        if (heaviest < w) heaviest = w;
      }
      if (S.max_weight < heaviest) {
        if (names[o] == in.objective)
          throw std::runtime_error("prepare: the objective " + in.objective + " has weight " + heaviest.str() +
                                   ", above the level's moments (" + S.max_weight.str() + ")");
        continue;
      }
      for (const auto& [key, v] : plan::evaluate_terms(f, S, terms)) {
        Coef& c = acc[o][key];
        c.r.resize(k + 1, 0);
        c.r[k] = v;
      }
    }
    bool open = false;
    for (auto& per : acc)
      for (auto& [key, c] : per) {
        if (c.fin) continue;
        c.r.resize(k + 1, 0);
        std::vector<std::uint64_t> ri(k + 1);
        for (std::size_t q = 0; q <= k; ++q) ri[q] = fs[q].mul(c.r[q], fs[q].inv(fs[q].i));
        exact::Rational a, bq;
        const bool ra = reconstruct(c.r, ps, k + 1, a), rb = reconstruct(ri, ps, k + 1, bq);
        const bool sa = ra && c.settled && c.value == exact::QI(a);
        const bool sb = rb && c.settled && c.value == exact::QI(exact::Rational(0), bq);
        if (ra && rb && fmpq_is_zero(a.get()) && fmpq_is_zero(bq.get())) {
          if (c.settled && c.value.is_zero()) c.fin = true;
          c.value = exact::QI(), c.settled = true;
        } else if (sa != sb) {
          c.fin = true;  // the value the previous prime's reconstruction had
        } else if (ra || rb) {
          const auto height = [](const exact::Rational& q) {
            return std::max(fmpz_bits(fmpq_numref(q.get())), fmpz_bits(fmpq_denref(q.get())));
          };
          c.value = ra && (!rb || height(a) <= height(bq)) ? exact::QI(a) : exact::QI(exact::Rational(0), bq);
          c.settled = true;
        } else {
          c.settled = false;
        }
        open = open || !c.fin;
      }
    out.primes = static_cast<int>(k + 1);
    if (!open) break;
  }
  for (std::size_t o = 0; o < names.size(); ++o) {
    auto& vec = out.observables[names[o]];
    for (const auto& [key, c] : acc[o])
      if (!c.value.is_zero()) vec.emplace_back(key, imaginary(key) ? c.value * exact::QI::i() : c.value);
  }
  out.seconds_observables = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();

  // the payload (docs/FILE_FORMATS.md §11.9)
  std::string sdp = "quantity\tkind\tvalue\n";
  sdp += "variables\texact\t" + std::to_string(out.variables) + '\n';
  sdp += "unit_key\texact\t" + std::to_string(out.unit_key) + '\n';
  sdp += "equalities\texact\t" + std::to_string(out.equalities) + '\n';
  sdp += "blocks\texact\t" + std::to_string(out.blocks) + '\n';
  sdp += "records\texact\t" + std::to_string(out.records) + '\n';
  sdp += "largest\texact\t" + std::to_string(out.largest) + '\n';
  plan::put_section(out.payload, "sdp", sdp);
  plan::put_section(out.payload, "blocks", blocks);
  {
    plan::SectionWriter w(out.payload, "entries");
    w.append(entries);
    w.finish();
  }
  plan::put_section(out.payload, "equalities", exact_rows);
  plan::put_section(out.payload, "unit", "key\tvalue\n" + std::to_string(out.unit_key) + "\t1\n");
  std::string objective = "sense\t" + in.sense + "\nname\t" + in.objective + '\n';
  std::string observables = "name\tkey\tvalue\n";
  for (const auto& [name, vec] : out.observables)
    for (const auto& [key, v] : vec) {
      observables += name + '\t' + std::to_string(key) + '\t' + v.str() + '\n';
      if (name == in.objective) objective += std::to_string(key) + '\t' + v.str() + '\n';
    }
  plan::put_section(out.payload, "objective", objective);
  plan::put_section(out.payload, "observables", observables);
  return out;
}

}  // namespace mqm::steps::prepare
