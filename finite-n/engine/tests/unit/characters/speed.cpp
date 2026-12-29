// Times SectorSpaces::invariants over every content of three letters with weight at most 2L, on Spin(9) x SU(N):
//   X  : vector (x) adjoint, boson, weight 2
//   Pi : vector (x) adjoint, boson, weight 4
//   psi: spinor (x) adjoint, fermion, weight 3.
// Usage: characters_speed N L
#include <chrono>
#include <cstdio>
#include <cstdlib>

#include "group/characters.h"

using namespace mqm::group;

int main(int argc, char** argv) {
  if (argc != 3) {
    std::fprintf(stderr, "usage: characters_speed N L\n");
    return 2;
  }
  const int n = std::atoi(argv[1]);
  const int level = std::atoi(argv[2]);
  std::vector<GroupFactor> factors{GroupFactor{"spin", GroupType::spin, 9, Role::global},
                                   GroupFactor{"gauge", GroupType::su, n, Role::gauge}};
  const auto make = [](RepKind spin_kind, bool fermion) {
    LetterRep l;
    l.parts.push_back(LetterRep::Part{0, spin_kind, {}});
    l.parts.push_back(LetterRep::Part{1, RepKind::adjoint, {}});
    l.fermion = fermion;
    return l;
  };
  std::vector<LetterRep> letters{make(RepKind::vector, false), make(RepKind::vector, false), make(RepKind::spinor, true)};
  const auto t0 = std::chrono::steady_clock::now();
  SectorSpaces spaces(factors, letters);
  long contents = 0;
  long long checksum = 0;
  for (int psi = 0; 3 * psi <= 2 * level; ++psi) {
    for (int pi = 0; 3 * psi + 4 * pi <= 2 * level; ++pi) {
      for (int x = 0; 3 * psi + 4 * pi + 2 * x <= 2 * level; ++x) {
        checksum += spaces.invariants({x, pi, psi});
        ++contents;
      }
    }
  }
  const auto t1 = std::chrono::steady_clock::now();
  std::printf("N=%d L=%d contents=%ld checksum=%lld wall=%.6f s\n", n, level, contents, checksum,
              std::chrono::duration<double>(t1 - t0).count());
  return 0;
}
