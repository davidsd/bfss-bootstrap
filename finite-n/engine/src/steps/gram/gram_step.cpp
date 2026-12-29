#include "steps/gram/gram_step.h"

#include <algorithm>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <map>
#include <memory>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

#include "exact/parallel.h"
#include "exact/qi.h"
#include "model/parse.h"
#include "plan/casimirs.h"
#include "plan/gram.h"
#include "plan/moments.h"
#include "plan/open_content.h"
#include "plan/payload.h"
#include "plan/plan.h"
#include "plan/sectors.h"
#include "plan/symmetries.h"
#include "plan/units.h"
#include "plan/valley.h"

namespace mqm::steps::gram {
namespace {

double since(std::chrono::steady_clock::time_point t) {
  return std::chrono::duration<double>(std::chrono::steady_clock::now() - t).count();
}

// TEMP (2026-11-24): one batch of the projected Gram as a file (MQM_GRAM_PARTS; run()'s comment). SDP
// blocks are numbered from 0 within the part; a block's line is kept without its number, a piece is the entries text
// of one SDP block (every line starts with that block's local number).
struct GramPart {
  std::vector<std::string> block_lines;
  std::vector<std::string> pieces;
  std::vector<std::int64_t> piece_sdp, piece_nz;
  std::int64_t sectors = 0, real_sectors = 0, key_coefficients = 0, imaginary = 0;
  int primes = 0;
};

std::uint64_t fnv1a(std::uint64_t h, const void* data, std::size_t n) {
  const unsigned char* p = static_cast<const unsigned char*>(data);
  for (std::size_t i = 0; i < n; ++i) h = (h ^ p[i]) * 1099511628211ull;
  return h;
}

std::string hex16(std::uint64_t h) {
  char buf[17];
  std::snprintf(buf, sizeof buf, "%016llx", static_cast<unsigned long long>(h));
  return buf;
}

void write_part(const std::string& path, const std::string& layout, std::size_t batch, std::size_t of, const GramPart& part) {
  const std::string tmp = path + ".tmp";
  {
    std::ofstream o(tmp, std::ios::binary | std::ios::trunc);
    if (!o) throw std::runtime_error("gram: cannot write " + tmp);
    o << "gram-part 1\nlayout " << layout << "\nbatch " << batch << " of " << of << "\ncounts " << part.sectors << ' '
      << part.real_sectors << ' ' << part.key_coefficients << ' ' << part.imaginary << ' ' << part.primes << "\nblocks "
      << part.block_lines.size() << '\n';
    for (const std::string& l : part.block_lines) o << l;
    o << "pieces " << part.pieces.size() << '\n';
    for (std::size_t t = 0; t < part.pieces.size(); ++t) {
      o << "piece " << part.piece_sdp[t] << ' ' << part.piece_nz[t] << ' ' << part.pieces[t].size() << '\n';
      o.write(part.pieces[t].data(), static_cast<std::streamsize>(part.pieces[t].size()));
    }
    o << "end\n";
    o.flush();
    if (!o) throw std::runtime_error("gram: writing " + tmp + " failed");
  }
  if (std::rename(tmp.c_str(), path.c_str()) != 0) throw std::runtime_error("gram: cannot rename " + tmp);
}

// false when the file is not there; throws when it is there and is not this layout's batch
bool read_part(const std::string& path, const std::string& layout, std::size_t batch, std::size_t of, GramPart& part) {
  std::ifstream in(path, std::ios::binary);
  if (!in) return false;
  const auto bad = [&](const std::string& what) { return std::runtime_error("gram: part " + path + ": " + what); };
  std::string word, lay;
  std::size_t b = 0, n = 0, count = 0;
  int version = 0;
  if (!(in >> word >> version) || word != "gram-part" || version != 1) throw bad("not a gram part");
  if (!(in >> word >> lay) || word != "layout") throw bad("no layout");
  if (lay != layout) throw bad("another layout (" + lay + ", this run " + layout + "): other blocks, selection or solved map");
  if (!(in >> word >> b >> word >> n) || b != batch || n != of) throw bad("another batch");
  if (!(in >> word >> part.sectors >> part.real_sectors >> part.key_coefficients >> part.imaginary >> part.primes) || word != "counts")
    throw bad("no counts");
  if (!(in >> word >> count) || word != "blocks") throw bad("no blocks");
  in.ignore(1);
  part.block_lines.resize(count);
  for (std::string& l : part.block_lines) {
    if (!std::getline(in, l)) throw bad("truncated blocks");
    l += '\n';
  }
  if (!(in >> word >> count) || word != "pieces") throw bad("no pieces");
  part.pieces.resize(count), part.piece_sdp.resize(count), part.piece_nz.resize(count);
  for (std::size_t t = 0; t < count; ++t) {
    std::size_t bytes = 0;
    if (!(in >> word >> part.piece_sdp[t] >> part.piece_nz[t] >> bytes) || word != "piece") throw bad("truncated pieces");
    in.ignore(1);
    part.pieces[t].resize(bytes);
    in.read(part.pieces[t].data(), static_cast<std::streamsize>(bytes));
    if (static_cast<std::size_t>(in.gcount()) != bytes) throw bad("a truncated piece");
  }
  if (!(in >> word) || word != "end") throw bad("no end mark");
  return true;
}

// a piece's lines moved from SDP block `from` to `to` (the number that starts every line)
std::string renumbered(const std::string& piece, std::int64_t from, std::int64_t to) {
  if (from == to) return piece;
  const std::string a = std::to_string(from) + '\t', b = std::to_string(to) + '\t';
  std::string out;
  out.reserve(piece.size() + piece.size() / 16);
  for (std::size_t at = 0; at < piece.size();) {
    if (piece.compare(at, a.size(), a) != 0) throw std::logic_error("gram: a part's piece has a line of another SDP block");
    const std::size_t nl = piece.find('\n', at);
    const std::size_t end = nl == std::string::npos ? piece.size() : nl + 1;
    out += b;
    out.append(piece, at + a.size(), end - at - a.size());
    at = end;
  }
  return out;
}

// TEMP (2026-11-23): the elimination payload's solved map, pivot key -> its combination of free keys
using SolvedMap = std::unordered_map<std::int64_t, std::vector<std::pair<std::int64_t, exact::QI>>>;
SolvedMap read_solved(const std::vector<std::byte>& elimination_payload) {
  SolvedMap m;
  std::istringstream in(plan::get_section(elimination_payload, "solved", "gram: the elimination payload"));
  std::string line;
  std::getline(in, line);  // header: key, free, coefficient
  while (std::getline(in, line)) {
    if (line.empty()) continue;
    const std::size_t a = line.find('\t'), b = a == std::string::npos ? a : line.find('\t', a + 1);
    if (b == std::string::npos) throw std::runtime_error("gram: a malformed solved line: " + line);
    m[std::stoll(line.substr(0, a))].emplace_back(std::stoll(line.substr(a + 1, b - a - 1)), exact::QI::parse(line.substr(b + 1)));
  }
  return m;
}

// One entry's key vector projected onto the free keys (every solved key replaced by its combination), ascending keys,
// zeros dropped
std::vector<std::pair<std::int64_t, exact::QI>> project_entry(const std::vector<std::pair<std::int64_t, exact::QI>>& ent,
                                                              const SolvedMap& solved) {
  std::map<std::int64_t, exact::QI> acc;
  for (const auto& [k, v] : ent) {
    const auto it = solved.find(k);
    if (it == solved.end()) {
      acc[k] += v;
    } else {
      for (const auto& [j, c] : it->second) acc[j] += v * c;
    }
  }
  std::vector<std::pair<std::int64_t, exact::QI>> out;
  out.reserve(acc.size());
  for (auto& [k, v] : acc)
    if (!v.is_zero()) out.emplace_back(k, std::move(v));
  return out;
}

// Everything modulo one prime that the Gram reads: the sectors read over it and the units selected over it (the same
// seeds give the same members at every prime). Built in place (the blocks point into it), so held by pointer.
struct PrimeUnits {
  struct Run {
    std::string key;
    std::unique_ptr<plan::BlockUnits> bu;
    plan::OpenContent R;
    group::Irrep lambda;
  };
  struct Job {
    std::size_t run = 0;
    std::vector<int> counts;
    plan::UnitBasis u;
    std::string error;
  };
  modp::Fp f;
  std::unique_ptr<plan::SectorReading> S;
  std::unique_ptr<plan::UnitsContext> ctx;
  std::vector<Run> runs;
  std::vector<Job> jobs;
  std::vector<plan::GramBlock> blocks;
  std::vector<std::string> names;
  std::int64_t units = 0;
};

}  // namespace

Output run(const Input& in) {
  Output out;
  const plan::Plan pl = plan::decode(in.plan_payload);
  const plan::KeysRecord rec = plan::read_keys(in.keys_payload, pl);
  const std::string coords = plan::get_section(in.rows_payload, "coordinates", "gram: the rows payload");
  const model::Model mdl = model::parse_model(in.model_text, in.model_name + ".model", in.model_name);
  const model::ExpandedModel ex = model::expand(mdl, in.settings, 1);
  const int threads = std::max(1, in.threads);
  const auto t0 = std::chrono::steady_clock::now();
  plan::OpenContents open(pl);
  const plan::Casimirs cas(pl);
  const std::map<std::string, plan::IrrepCensus> census = plan::operator_census(pl);
  const std::vector<plan::SymmetryAction> actions = plan::nonscalar_actions(mdl, ex, pl);
  // a block's key: its irrep, then the values of the applied scalar symmetries and charges on the content (contents of
  // different values pair to zero: separate blocks)
  const auto signs_of = [&](const std::vector<int>& counts) {
    std::string s;
    for (const auto& sym : pl.symmetries)
      if (sym.applied && sym.action == plan::SectorAction::scalar && sym.kind != model::Symmetry::Kind::antiunitary) {
        s += sym.name + '=' + pl.scalar(sym, counts).str() + ',';
      } else if (sym.applied && sym.action == plan::SectorAction::charge) {
        exact::Rational q(0);
        for (std::size_t l = 0; l < counts.size(); ++l) q += sym.charge[l] * exact::Rational(counts[l]);
        s += sym.name + '=' + q.str() + ',';
      }
    return s;
  };
  // TEMP (2026-11-23): the valley cut on unit contents (Input::elimination_payload's comment), the
  // projection and the batches
  int valley_cut2 = 0;
  // MQM_VALLEY_ROWS_ONLY=1 (test): the valley cut on the relations alone; the positivity rows are all kept
  if (const plan::ValleyCut valley = plan::valley_cut(); valley.cut2 > 0 && !std::getenv("MQM_VALLEY_ROWS_ONLY")) valley_cut2 = valley.cut2;
  const auto growth2 = [&](const std::vector<int>& counts) {
    int g = 0;
    for (std::size_t l = 0; l < counts.size() && l < pl.letters.size(); ++l) {
      if (pl.letters[l].name == "X") g += 2 * counts[l];
      else if (pl.letters[l].name == "Pi") g += counts[l];
    }
    return g;
  };
  const bool project = !in.elimination_payload.empty();
  // a batch's budget in squared block sizes (MQM_GRAM_BATCH; default 2^20); one batch without a projection
  // 2026-12-02, build n43: MQM_GRAM_BATCH without a projection too -- the Gram in KEY coordinates in
  // batches of blocks, each batch through the sectors and the primes on its own, so that no process holds the whole
  // Gram (SU(4) L12: ~8e10 coefficients); with MQM_GRAM_PARTS / MQM_GRAM_PART the batches are separate runs (nodes)
  // and the assembled payload has the bytes of the run in one batch.
  const double batch_budget = std::getenv("MQM_GRAM_BATCH") ? std::strtod(std::getenv("MQM_GRAM_BATCH"), nullptr)
                              : project ? static_cast<double>(std::size_t{1} << 20) : 0.0;
  bool batched = false;            // set once the batches are known (more than one)
  std::vector<std::size_t> cur;    // the current batch's blocks (indices into every field's blocks: the same order)
  bool drops_counted = false;
  std::vector<std::unique_ptr<PrimeUnits>> primes;
  double more_units = 0;
  // the sectors and units over a field the exact driver asks for (each prime, and its conjugate field for sectors
  // that are not real), built once per field
  const auto subset = [&](const PrimeUnits& P) -> plan::GramPrimeInputs {
    if (!batched) return {P.S.get(), P.blocks};
    plan::GramPrimeInputs r;
    r.S = P.S.get();
    for (const std::size_t b : cur) r.blocks.push_back(P.blocks[b]);
    return r;
  };
  const auto inputs = [&](const modp::Fp& fk) -> plan::GramPrimeInputs {
    for (const auto& P : primes)
      if (P->f.p == fk.p && P->f.i == fk.i) return subset(*P);
    const auto tu = std::chrono::steady_clock::now();
    // the latest earlier field's units (this prime's other square root of -1 included), replayed at this one when its
    // prime is wide (any wide prime's selection lifts: plan::replay_units' margin; measured 2026-10-08 SU(3) L11: the
    // conjugate field selected afresh instead costs +2.1 GB)
    const PrimeUnits* first = nullptr;
    for (const auto& Q : primes)
      if (Q->f.wide()) first = Q.get();
    primes.push_back(std::make_unique<PrimeUnits>());
    PrimeUnits& P = *primes.back();
    P.f = fk;
    P.S = std::make_unique<plan::SectorReading>(plan::read_sectors(P.f, pl, rec, coords, actions, threads));
    P.ctx = std::make_unique<plan::UnitsContext>(P.f, pl, cas, 0x756E697473ull);
    P.ctx->symmetries = plan::unit_symmetries(mdl, ex, pl);
    for (const auto& [key, b] : census) {
      if (!P.ctx->representative(b.irrep)) continue;  // one block per conjugate pair
      PrimeUnits::Run r;
      r.key = key;
      r.R = open.of(b.irrep);
      r.lambda = b.irrep;
      r.bu = std::make_unique<plan::BlockUnits>(*P.ctx, r.R, b.irrep);
      for (const auto& [counts, mult] : b.contents) {
        // the content's own diagonal entry <O^dagger O> has twice its growth: 2 * growth2 >= CUT2 drops exactly the units
        // of every entry the prepare step's filter would remove (a unit under the cut pairs only with units under it)
        if (valley_cut2 > 0 && 2 * growth2(counts) >= valley_cut2) {
          if (!drops_counted) ++out.contents_dropped;
          continue;
        }
        P.jobs.push_back(PrimeUnits::Job{P.runs.size(), counts, {}, {}});
      }
      P.runs.push_back(std::move(r));
    }
    drops_counted = true;
    exact::parallel_for(P.jobs.size(), threads, [&](std::size_t j) {
      try {
        // a later field: the first prime's selection replayed when that prime is wide (plan::replay_units' margin: no point
        // evaluated, no search), else selected afresh
        if (first && j < first->jobs.size() && first->jobs[j].counts == P.jobs[j].counts) {
          std::optional<plan::UnitBasis> u = plan::replay_units(first->jobs[j].u, first->f, nullptr, nullptr, P.f);
          if (u) {
            P.jobs[j].u = std::move(*u);
            return;
          }
        }
        P.jobs[j].u = P.runs[P.jobs[j].run].bu->select(P.jobs[j].counts, 0x756E697473ull, 0);
      } catch (const std::exception& e) {
        P.jobs[j].error = e.what();
      }
    });
    std::map<std::string, plan::GramBlock> keyed;
    for (const PrimeUnits::Job& job : P.jobs) {
      if (!job.error.empty()) throw std::runtime_error("gram: a unit selection failed: " + job.error);
      if (job.u.members.empty()) continue;
      const PrimeUnits::Run& r = P.runs[job.run];
      plan::GramBlock& g = keyed[r.key + '|' + signs_of(job.counts)];
      g.units = r.bu.get(), g.R = r.R, g.lambda = r.lambda;
      g.contents.push_back(&job.u);
      P.units += static_cast<std::int64_t>(job.u.members.size());
    }
    for (auto& [key, g] : keyed) P.blocks.push_back(g), P.names.push_back(key);
    if (primes.size() > 1) more_units += since(tu);
    if (batched && P.names != primes.front()->names)  // the batches index every field's blocks alike
      throw std::runtime_error("gram: a later field's blocks differ from the first field's (batched Gram)");
    // the driver reads a field during its own prime only: once this field's units are built, the fields of earlier primes
    // are released (measured 2026-10-08 SU(3) L11: every prime's sectors and units kept, ~1.8 GB each, past 10 GiB at the
    // second prime and 11 GB at the third). Batched (TEMP): the first field and the two latest are kept,
    // every batch goes through the same primes again.
    if (!batched) {
      for (std::size_t q = primes.size(); q-- > 0;)
        if (primes[q]->f.p != fk.p) primes.erase(primes.begin() + static_cast<std::ptrdiff_t>(q));
    } else {
      while (primes.size() > 3) primes.erase(primes.begin() + 1);
    }
    return subset(P);
  };
  inputs(plan::gram_exact_field(0));  // the first prime's units: the exact driver's first field
  out.seconds_units = since(t0);
  if (const char* nf = std::getenv("MQM_GRAM_NULLFREE")) {  // TEMP : the null-free selection's counts
    std::int64_t draws = 0, rank = 0, dropped = 0, units = 0, rows = 0;
    for (const PrimeUnits::Job& job : primes.front()->jobs) {
      draws += job.u.null_draws, rank += job.u.null_rank, dropped += job.u.null_dropped;
      units += static_cast<std::int64_t>(job.u.members.size());
      for (const auto& sec : job.u.sectors) rows += static_cast<std::int64_t>(sec.rows.size());
    }
    std::fprintf(stderr, "gram: null-free (MQM_GRAM_NULLFREE=%s): %lld null leading terms found in %lld draws, %lld of %lld rows dropped, %lld kept, units %.1f s\n",
                 nf, static_cast<long long>(rank), static_cast<long long>(draws), static_cast<long long>(dropped),
                 static_cast<long long>(units), static_cast<long long>(rows), out.seconds_units);
  }
  // the first prime's block names and counts, kept: its fields are released when the second prime's units are built
  const std::vector<std::string> names0 = primes.front()->names;
  out.units = primes.front()->units;
  out.blocks = static_cast<std::int64_t>(primes.front()->blocks.size());
  // TEMP (2026-11-23): the batches (Input::elimination_payload): blocks in order, a new batch once the squared
  // sizes pass the budget (a larger block alone); a single batch without a projection or under the budget
  std::vector<std::vector<std::size_t>> batches;
  std::vector<double> block_rows;  // each block's units (the batches' sizes; the parts' layout)
  {
    const PrimeUnits& P0 = *primes.front();
    std::vector<std::size_t> one;
    double used = 0;
    for (std::size_t b = 0; b < P0.blocks.size(); ++b) {
      double d = 0;
      for (const plan::UnitBasis* u : P0.blocks[b].contents) d += static_cast<double>(u->members.size());
      block_rows.push_back(d);
      if (batch_budget > 0 && !one.empty() && used + d * d > batch_budget) batches.push_back(std::move(one)), one.clear(), used = 0;
      one.push_back(b), used += d * d;
    }
    if (!one.empty()) batches.push_back(std::move(one));
  }
  batched = batches.size() > 1;
  out.batches = static_cast<std::int64_t>(batches.size());
  const SolvedMap solved = project ? read_solved(in.elimination_payload) : SolvedMap{};
  if (project || valley_cut2 > 0 || batched)
    std::fprintf(stderr, "gram: %s%zu batches over %zu blocks (budget %.3g squared rows), %lld unit contents dropped by the valley cut 2g >= %d, solved map of %zu keys\n",
                 project ? "projected onto the free keys, " : "", batches.size(), primes.front()->blocks.size(), batch_budget,
                 static_cast<long long>(out.contents_dropped), valley_cut2, solved.size());
  // TEMP (2026-11-24): the batches as separate runs (they are independent: each goes through the key
  // sectors on its own). MQM_GRAM_PARTS=DIR: a batch's block lines and entries are kept in DIR/part_<k>_of_<n>.bin and a
  // batch whose part is there is read instead of computed. With MQM_GRAM_PART=k[,k2,...] only those batches are
  // computed and written and nothing is assembled (Output::parts_only: the driver stops); without it the run
  // assembles, computing the parts that are missing. A part carries the layout's hash (every batch's blocks with their
  // names and sizes, and the solved map's bytes), so a part of another selection, budget or elimination is refused.
  // MQM_GRAM_LIST_BATCHES=1: the batches listed, nothing computed.
  const char* parts_dir = std::getenv("MQM_GRAM_PARTS");  // (build n43: in key coordinates too)
  std::set<std::size_t> only;
  if (const char* po = std::getenv("MQM_GRAM_PART")) {
    if (!parts_dir) throw std::runtime_error("gram: MQM_GRAM_PART needs MQM_GRAM_PARTS");
    std::istringstream ps(po);
    for (std::string tok; std::getline(ps, tok, ',');)
      if (!tok.empty()) only.insert(static_cast<std::size_t>(std::stoull(tok)));
    for (const std::size_t k : only)
      if (k < 1 || k > batches.size()) throw std::runtime_error("gram: MQM_GRAM_PART: no batch " + std::to_string(k) + " of " + std::to_string(batches.size()));
  }
  std::string layout;
  if (parts_dir || std::getenv("MQM_GRAM_LIST_BATCHES")) {
    std::uint64_t h = 14695981039346656037ull;
    for (std::size_t bt = 0; bt < batches.size(); ++bt) {
      double sq = 0;
      for (const std::size_t b : batches[bt]) {
        const std::string item = std::to_string(bt) + '|' + names0[b] + ':' + std::to_string(static_cast<long long>(block_rows[b])) + ';';
        h = fnv1a(h, item.data(), item.size());
        sq += block_rows[b] * block_rows[b];
      }
      std::fprintf(stderr, "gram: batch %zu of %zu: blocks %zu to %zu, %.4g squared rows\n", bt + 1, batches.size(),
                   batches[bt].front(), batches[bt].back(), sq);
    }
    h = fnv1a(h, in.elimination_payload.data(), in.elimination_payload.size());
    layout = hex16(h);
    std::fprintf(stderr, "gram: layout %s%s%s\n", layout.c_str(), parts_dir ? ", parts in " : "", parts_dir ? parts_dir : "");
    if (std::getenv("MQM_GRAM_LIST_BATCHES")) {
      out.parts_only = true;
      return out;
    }
  }
  const auto tg = std::chrono::steady_clock::now();
  // the payload (docs/FILE_FORMATS.md §11.8), already in the SDP's layout: one SDP block per (block, sector of its
  // units' adapted bases) with rows, its rows the sector's rows content by content; entries in the lower triangle
  // (row >= col) as key vectors, so the prepare step copies the section as it is. Batched: the blocks section after the
  // entries (sections are found by name)
  std::string blocks = "sdpblock\tblock\tname\tsector\treal\tsize\trows\n";
  std::int64_t nsdp = 0;
  plan::SectionWriter w(out.payload, "entries");
  w.append("sdpblock\trow\tcol\tkey\tvalue\n");
  for (std::size_t bt = 0; bt < batches.size(); ++bt) {
    cur = batches[bt];
    if (!only.empty() && !only.count(bt + 1)) continue;  // another run's batch
    const auto tb = std::chrono::steady_clock::now();
    const std::string ppath = parts_dir ? std::string(parts_dir) + "/part_" + std::to_string(bt + 1) + "_of_" + std::to_string(batches.size()) + ".bin"
                                        : std::string();
    GramPart part;
    const bool read = parts_dir && read_part(ppath, layout, bt + 1, batches.size(), part);
    if (read && !only.empty()) {
      std::fprintf(stderr, "gram: batch %zu of %zu: its part is there (%s), not computed again\n", bt + 1, batches.size(), ppath.c_str());
      continue;
    }
    // SDP blocks numbered from `base`: the payload's own numbers, or from 0 in a part (moved when assembled)
    const std::int64_t base = parts_dir ? 0 : nsdp;
    if (!read) {
      plan::GramExactStats xs;
      std::vector<plan::GramExact> X = plan::gram_entries_exact(mdl, ex, pl, cas, inputs, threads, &xs, in.cache_dir);
      if (X.size() != cur.size()) throw std::logic_error("gram: a batch's blocks and its exact entries differ in number");
      part.primes = xs.primes, part.key_coefficients = xs.coefficients, part.imaginary = xs.imaginary;
      std::vector<std::vector<std::int64_t>> sdp_of(X.size());  // [block in batch][sector] -> SDP block (-1: no rows)
      for (std::size_t b = 0; b < X.size(); ++b)
        for (const auto& sec : X[b].sectors) {
          std::string rows;
          std::int64_t size = 0;
          for (std::size_t c = 0; c < sec.rows.size(); ++c) {
            if (c) rows += ',';
            rows += std::to_string(sec.rows[c]);
            size += sec.rows[c];
          }
          ++part.sectors;
          part.real_sectors += sec.real ? 1 : 0;
          sdp_of[b].push_back(size ? base + static_cast<std::int64_t>(part.block_lines.size()) : -1);
          if (!size) continue;
          part.block_lines.push_back(std::to_string(cur[b]) + '\t' + names0[cur[b]] + '\t' + sec.label + '\t' + (sec.real ? '1' : '0') +
                                     '\t' + std::to_string(size) + '\t' + rows + '\n');
        }
      // the entries' text per (block, sector), in parallel when projected (each entry's combination is independent)
      std::vector<std::pair<std::size_t, std::size_t>> items;
      for (std::size_t b = 0; b < X.size(); ++b)
        for (std::size_t sc = 0; sc < X[b].sectors.size(); ++sc)
          if (sdp_of[b][sc] >= 0) items.emplace_back(b, sc);
      part.pieces.assign(items.size(), std::string());
      part.piece_nz.assign(items.size(), 0);
      part.piece_sdp.resize(items.size());
      for (std::size_t t = 0; t < items.size(); ++t) part.piece_sdp[t] = sdp_of[items[t].first][items[t].second] - base;
      // The work in units of (item, pair of contents, a run of that pair's entries), each its own text, joined in order
      // after: the same bytes as item by item. (An item each before: a batch that is one large block, or the largest
      // sector of a block, was projected on one thread -- measured SU(2) L15, the batch of blocks 185-226: 10 min and
      // more on one core after its last sector, 31 threads idle; an entry's projection multiplies its key coefficients
      // by the solved map's 4,900-bit rationals.)
      struct Unit {
        std::size_t item, pair, lo, hi;
      };
      std::vector<Unit> units;
      std::vector<std::size_t> first(items.size() + 1, 0);
      constexpr std::size_t kRun = 64;
      for (std::size_t t = 0; t < items.size(); ++t) {
        first[t] = units.size();
        const auto& sec = X[items[t].first].sectors[items[t].second];
        for (std::size_t pi = 0; pi < sec.pairs.size(); ++pi)
          for (std::size_t lo = 0; lo < sec.pairs[pi].entries.size(); lo += kRun)
            units.push_back(Unit{t, pi, lo, std::min(lo + kRun, sec.pairs[pi].entries.size())});
      }
      first[items.size()] = units.size();
      std::vector<std::string> utext(units.size());
      std::vector<std::int64_t> unz(units.size(), 0);
      // per item: each content's first row in the SDP block
      std::vector<std::vector<std::int64_t>> offs(items.size());
      for (std::size_t t = 0; t < items.size(); ++t) {
        const auto& sec = X[items[t].first].sectors[items[t].second];
        offs[t].assign(sec.rows.size() + 1, 0);
        for (std::size_t c = 0; c < sec.rows.size(); ++c) offs[t][c + 1] = offs[t][c] + sec.rows[c];
      }
      // (build n31: in threads whether projecting or not -- each unit writes its own text; one thread
      // without the projection before: the payload's 60.5 million lines at SU(4) L10. MQM_GRAM_TEXT_SERIAL=1: as before)
      static const bool text_serial = std::getenv("MQM_GRAM_TEXT_SERIAL") != nullptr;
      exact::parallel_for(units.size(), (project || !text_serial) ? threads : 1, [&](std::size_t u) {
        const Unit& un = units[u];
        const auto [b, sc] = items[un.item];
        const auto& sec = X[b].sectors[sc];
        const std::vector<std::int64_t>& off = offs[un.item];
        const std::string sb = std::to_string(sdp_of[b][sc]) + '\t';
        std::string& piece = utext[u];
        const auto& pr = sec.pairs[un.pair];
        const std::int64_t rj = sec.rows[static_cast<std::size_t>(pr.j)];
        for (std::size_t e = un.lo; e < un.hi; ++e) {
          if (pr.entries[e].empty()) continue;
          // row pair (a, b2) at a * rows[j] + b2, i <= j: the entry sits at (off_i + a, off_j + b2); stored transposed
          // (row >= col)
          const std::int64_t a = static_cast<std::int64_t>(e) / rj, b2 = static_cast<std::int64_t>(e) % rj;
          const std::string rc = std::to_string(off[static_cast<std::size_t>(pr.j)] + b2) + '\t' +
                                 std::to_string(off[static_cast<std::size_t>(pr.i)] + a) + '\t';
          if (project) {
            for (const auto& [key, v] : project_entry(pr.entries[e], solved)) piece += sb + rc + std::to_string(key) + '\t' + v.str() + '\n', ++unz[u];
          } else {
            for (const auto& [key, v] : pr.entries[e]) piece += sb + rc + std::to_string(key) + '\t' + v.str() + '\n', ++unz[u];
          }
        }
      });
      for (std::size_t t = 0; t < items.size(); ++t) {
        std::size_t bytes = 0;
        for (std::size_t u = first[t]; u < first[t + 1]; ++u) bytes += utext[u].size();
        part.pieces[t].reserve(bytes);
        for (std::size_t u = first[t]; u < first[t + 1]; ++u) {
          part.pieces[t] += utext[u];
          part.piece_nz[t] += unz[u];
          std::string().swap(utext[u]);
        }
      }
      X.clear();
      X.shrink_to_fit();
      if (parts_dir) write_part(ppath, layout, bt + 1, batches.size(), part);
    }
    if (batched || parts_dir)
      std::fprintf(stderr, "gram: batch %zu of %zu (%zu blocks): %lld key coefficients, %.1f s%s\n", bt + 1, batches.size(),
                   cur.size(), static_cast<long long>(part.key_coefficients), since(tb),
                   read ? " (part read)" : parts_dir ? " (part written)" : "");
    if (!only.empty()) continue;  // this run only writes parts
    // the batch joins the payload: its SDP blocks follow those already there
    out.primes = std::max(out.primes, part.primes);
    out.key_coefficients += part.key_coefficients;
    out.imaginary += part.imaginary;
    out.sectors += part.sectors;
    out.real_sectors += part.real_sectors;
    for (std::size_t k = 0; k < part.block_lines.size(); ++k)
      blocks += std::to_string(nsdp + static_cast<std::int64_t>(k)) + '\t' + part.block_lines[k];
    for (std::size_t t = 0; t < part.pieces.size(); ++t) {
      const std::int64_t local = base + part.piece_sdp[t];  // the number its lines start with
      w.append(parts_dir ? renumbered(part.pieces[t], local, nsdp + part.piece_sdp[t]) : part.pieces[t]);
      out.coefficients += part.piece_nz[t];
      std::string().swap(part.pieces[t]);
    }
    nsdp += static_cast<std::int64_t>(part.block_lines.size());
  }
  if (!only.empty()) {
    out.parts_only = true;
    return out;
  }
  w.finish();
  plan::put_section(out.payload, "blocks", blocks);
  out.seconds_more_units = more_units;
  out.seconds_gram = since(tg) - more_units;
  if (!project) out.key_coefficients = out.coefficients;

  std::string counts = "quantity\tkind\tvalue\n";
  counts += "blocks\texact\t" + std::to_string(out.blocks) + '\n';
  counts += "sectors\texact\t" + std::to_string(out.sectors) + '\n';
  counts += "units\texact\t" + std::to_string(out.units) + '\n';
  counts += "coefficients\texact\t" + std::to_string(out.coefficients) + '\n';
  counts += "primes\texact\t" + std::to_string(out.primes) + '\n';
  plan::put_section(out.payload, "gram", counts);
  return out;
}

}  // namespace mqm::steps::gram
