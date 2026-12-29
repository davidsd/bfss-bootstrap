#pragma once
// The solve step, version "sdpa_dd" (docs/SDP.md §1, docs/DESIGN.md §7 "solve"): the prepared SDP (key coordinates,
// the rows as equalities) in the free form SDPA takes -- every key an affine function of the elimination's free keys,
// the unit moment fixed to 1 -- written exactly to 40 digits, solved by SDPA-DD (double-double) with its full ladder:
// epsilonStar 1e-20 -> 1e-15 -> 1e-12 -> 1e-10, then lambdaStar 1e4 (the old engine's SdpaDDTask, never shortened).
#include <cmath>
#include <cstdint>
#include <functional>
#include <string>
#include <utility>
#include <vector>

namespace mqm::steps::solve {

inline constexpr const char* kStep = "solve";
inline constexpr const char* kVersion = "sdpa_dd";

struct Input {
  std::vector<std::byte> prepare_payload;      // docs/FILE_FORMATS.md §11.9
  std::vector<std::byte> elimination_payload;  // §11.7: `free` and `solved` (the exact solved map of the same rows)
  std::string binary;                          // sdpa_dd (empty: $HOME/.local/bin/sdpa_dd)
  std::string probe_binary;                    // the probes' SDPA (empty: binary); the main solve alone on another build
  std::string workdir;                         // scratch directory for the solver's files (empty: a temporary one)
  int threads = 1;                             // OpenMP threads of the solver, and the step's own threads
  std::function<void(const std::string&)> progress;  // one line per stage and probe (empty: silent)
  bool kernels_only = false;  // diagnosis: reduce by common kernels alone, write the input, no solve
  // TEMP (2026-11-24): per key its weight (letters X 2, Pi 4, psi 3 in bfss), for the graded probes
  // (MQM_PROBE_GRADED); empty: unknown, no graded probes
  std::vector<int> key_weight;
  std::vector<int> key_growth2;  // per key 2g = 2 #X + #Pi, the valley growth doubled (bfss letters)
  // A support scan (gram_bench MQM_SCAN; the SDP built once, each direction cached, several SDPA runs at a time):
  // max cos(t) x / sx + sin(t) y / sy at t = 2 pi k / angles. The reductions run once with the payload's
  // objective and every direction they remove is checked exactly to leave both observables unchanged (else the step
  // throws: a scan angle would miss an unbounded direction); the SDP is written once and each angle replaces its objective
  // line; `workers` SDPA processes at a time (threads / workers OpenMP threads each), each with the full ladder; an
  // angle's JSON line is appended to `cache` when it is solved, and angles found there are not solved again.
  struct Scan {
    std::string x_name, y_name;
    std::vector<std::pair<std::int64_t, std::string>> x, y;  // the observables' key vectors (key, exact coefficient)
    double sx = 1, sy = 1;
    int angles = 0, workers = 1;  // angles 0: no scan
    std::string cache;
    // an angle the binary leaves without a result after `dd_rungs` rungs of the ladder goes to this build (SU(2) L14 x8 max:
    // SDPA-DD stalled at a 1.4e-3 gap, sdpa-qd-omp converged); empty: the binary's full ladder alone
    std::string fallback_binary;
    int dd_rungs = 2;              // 0 with a fallback: straight to it (SU(2) L14: SDPA-DD stalls at every direction tried)
    double fallback_eps = 1e-20;   // the fallback's epsilonStar (a scan for a figure: 1e-12 is ample)
    // adaptive refinement after the uniform angles (refine_rounds > 0): each round adds directions between two
    // neighbouring bounded directions whose piece of boundary is not resolved -- the outer vertex farther than refine_gap
    // from the chord of the touching points, or a touching point farther than refine_len from the vertex -- both in the
    // plane (x / sx, y / sy); every direction on the grid of angles * 2^refine_depth
    int refine_rounds = 0, refine_depth = 10;
    double refine_gap = 1e-3, refine_len = 0.02;
    // only pieces meeting this box (x0, x1, y0, y1 in the observables' units) are refined: the window of a figure (an
    // unbounded level's boundary approaching an asymptote is otherwise followed to the grid's limit)
    double refine_box[4] = {-HUGE_VAL, HUGE_VAL, -HUGE_VAL, HUGE_VAL};
    std::vector<long> only;  // the uniform angles to solve (k of `angles`); empty: all of them
  } scan;
};

struct ScanPoint {
  long k = 0, angles = 0;  // the direction: k / angles of a turn (reduced)
  double theta = 0;
  std::string phase;
  std::string solver = "primary";  // or "fallback": Scan::fallback_binary gave the result
  std::string primal, dual;
  double bound = 0;     // max over the feasible set of a x + b y (c_0 - objValDual): meaningful at pdOPT
  double x = 0, y = 0;  // the observables at SDPA's primal point (where the support line touches)
  double seconds = 0;
  bool cached = false;
};

struct Attempt {
  double epsilon_star = 0, lambda_star = 0;
  std::string phase;
  double seconds = 0;
};

struct Output {
  // optimal (pdOPT), unbounded_or_infeasible (pUNBD, pFEAS_dINF), infeasible (pINF_dFEAS, dUNBD, pdINF: numerically, a proof
  // needs the exact Farkas certificate), or unknown (any other phase: a non-result)
  std::string status;
  std::string phase;
  std::string primal, dual;          // the objective values as SDPA prints them, plus the constant (full precision)
  double bound = 0;                  // the certified side for the sense (min: the dual value; max: minus it)
  std::int64_t variables = 0, blocks = 0, triplets = 0;
  std::int64_t kernel_dropped = 0, blocks_dropped = 0;  // rows of common kernels dropped; blocks left with no row
  std::int64_t recession_variables = 0, recession_rows = 0;  // free variables projected out; block rows they removed
  std::int64_t lineality_variables = 0;  // free variables fixed to 0 along lineality directions (matrices cancelling)
  std::int64_t phased_rows = 0;          // block rows multiplied by i to make their (Hermitian) block real
  std::int64_t probes = 0, probe_directions = 0;  // recession probe SDPs solved; directions they gave, accepted exactly
  std::int64_t drift_directions = 0;     // of those, from the solver's primal drift (a breakdown of the first rung)
  std::string probe_log;                 // one line per probe
  // certify (TEMP switch MQM_CERTIFY until every cell is verified): the certificate written for the solved problem
  // (docs/FILE_FORMATS.md §10), its exact bound p/q, or why none was produced
  std::string certificate, certified_bound, certify_failure;
  double seconds_certify = 0;
  std::vector<Attempt> attempts;
  std::vector<ScanPoint> scan;  // a support scan's angles, in angle order (Input::scan)
  double seconds_form = 0, seconds_solve = 0;
  // within seconds_form: payloads read, the blocks' images streamed, the reductions (probes included), the SDPA input
  double seconds_read = 0, seconds_images = 0, seconds_reduce = 0, seconds_probes = 0, seconds_write = 0;
};

// Throws std::runtime_error for malformed payloads, a complex block (not handled yet), or a missing solver.
Output run(const Input& in);

}  // namespace mqm::steps::solve
