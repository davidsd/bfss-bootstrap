#pragma once
// MQM_VALLEY=CUT2[,Q2[,H2]], the cut on relations and positivity rows of growing operators (letters X and Pi; growth
// g = #X + #Pi/2, given doubled), read in one place for the rows, Gram and prepare steps:
//   CUT2  relations with a nonzero on a key of growth 2g >= CUT2 are dropped, and the Gram rows of such entries;
//         999: off;
//   Q2    relations whose multiplier has 2g >= Q2 are dropped: the two-sided families only, or, with
//         MQM_VALLEY_ALL_SIDES=1, every dynamical family (generators Q and H, whichever side they stand on);
//   H2    the same threshold for the generator H (Q2 when absent).
// Dropping relations or whole Gram rows is a relaxation. Anything else in the variable (a fourth number, a number that is
// not a positive integer, MQM_VALLEY_ALL_SIDES without Q2) stops the run: an earlier version read the first two numbers
// and ignored the rest, which gave other relations than asked for and no message.
#include <algorithm>
#include <cstddef>
#include <cstdlib>
#include <stdexcept>
#include <string>
#include <vector>

namespace mqm::plan {

struct ValleyCut {
  int cut2 = 0;            // 0: MQM_VALLEY not set
  int q2 = 0, h2 = 0;      // 0: no cut on multipliers
  bool all_sides = false;
};

inline ValleyCut valley_cut() {
  ValleyCut c;
  c.all_sides = std::getenv("MQM_VALLEY_ALL_SIDES") != nullptr;
  const char* env = std::getenv("MQM_VALLEY");
  if (!env) {
    if (c.all_sides) throw std::runtime_error("MQM_VALLEY_ALL_SIDES is set without MQM_VALLEY=CUT2,Q2[,H2]");
    return c;
  }
  const std::string text = env;
  std::vector<int> v;
  for (std::size_t a = 0; a <= text.size();) {
    const std::size_t e = std::min(text.find(',', a), text.size());
    const std::string tok = text.substr(a, e - a);
    if (tok.empty() || tok.size() > 6 || tok.find_first_not_of("0123456789") != std::string::npos || std::stoi(tok) < 1)
      throw std::runtime_error("MQM_VALLEY=" + text + ": '" + tok + "' is not a positive integer (CUT2[,Q2[,H2]]; 999 = off)");
    v.push_back(std::stoi(tok));
    a = e + 1;
  }
  if (v.size() > 3) throw std::runtime_error("MQM_VALLEY=" + text + ": more than three numbers (CUT2[,Q2[,H2]])");
  if (c.all_sides && v.size() < 2) throw std::runtime_error("MQM_VALLEY_ALL_SIDES needs MQM_VALLEY=CUT2,Q2[,H2]; MQM_VALLEY=" + text);
  c.cut2 = v[0];
  if (v.size() > 1) c.q2 = c.h2 = v[1];
  if (v.size() > 2) c.h2 = v[2];
  return c;
}

}  // namespace mqm::plan
