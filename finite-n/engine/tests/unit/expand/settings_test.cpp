// Settings::parse, the binding of parameters, and the errors that only binding reveals (model/expand.h).
#include <string>

#include "check.h"

using namespace mqm;
using namespace mqm::expand_test;

namespace {

void parse_settings() {
  CHECK(model::Settings::parse("").values.empty());
  CHECK(model::Settings::parse("-").values.empty());
  const model::Settings s = model::Settings::parse("N=2,d=3,c=-3/4");
  CHECK(s.values.size() == 3);
  CHECK(s.values[0].first == "N" && s.values[0].second == Rational(2));
  CHECK(s.values[1].first == "d" && s.values[1].second == Rational(3));
  CHECK(s.values[2].first == "c" && s.values[2].second == Rational(-3, 4));
  CHECK(model::Settings::parse("mu=6/4").values[0].second == Rational(3, 2));
  for (const char* bad : {"N", "N=", "=2", "2=3", "N=2,", ",N=2", "N=2,,d=3", "N=x", "N=2.5", "N=2,N=3", "N = 2", "N=1/0"}) {
    CHECK_THROWS(std::invalid_argument, model::Settings::parse(bad));
  }
}

void binding() {
  const char* text = R"(model bind
parameter a : rational
parameter N : integer
parameter b : rational = 5
parameter M : integer = 2
group g : SU(N) role=gauge
group h : SO(M) role=global
rep A = g.adjoint
rep V = h.vector
letter X : boson real rep=(V, A) weight=1 dagger=+1
operator O even none = a b X[I, x] X[I, x]
)";
  const model::Model m = parse(text, "bind");
  // Integer parameters from the settings or their defaults; rational ones are numbers only when set.
  const model::ExpandedModel e = model::expand(m, model::Settings::parse("N=3,b=1/2"), 1);
  CHECK(e.symbolic.names == std::vector<std::string>{"a"});
  CHECK(e.bound.size() == 3);
  CHECK(e.bound[0].first == "N" && e.bound[0].second == Rational(3));
  CHECK(e.bound[1].first == "b" && e.bound[1].second == Rational(1, 2));
  CHECK(e.bound[2].first == "M" && e.bound[2].second == Rational(2));
  CHECK(e.groups.size() == 2 && e.groups[0].n == 3 && e.groups[1].n == 2);
  CHECK(e.reps.size() == 2 && e.reps[0].first == "A" && e.reps[0].second->dim == 8 && e.reps[1].second->dim == 2);
  CHECK(e.components.size() == 16);
  // O = (a/2) sum g_xx X X: coefficient a/2 * 2 = a for x < 7, a/2 * 6 = 3a for x = 7.
  const Symbol& o = e.op("O").components[0];
  CHECK(o.terms().size() == 16);
  for (const auto& [mono, c] : o.terms()) {
    const bool last = mono.bosons.size() == 1 && e.components.index_of(mono.bosons[0].first)[1] == 7;
    CHECK(c == ParamPoly::monomial({1}, last ? q(3) : q(1)));
  }
  const model::ExpandedModel e2 = model::expand(m, model::Settings::parse("N=2,a=1,M=3"), 1);
  CHECK(e2.symbolic.names == std::vector<std::string>{"b"});   // a rational default is not a setting
  CHECK(e2.components.size() == 9);
  // What only binding reveals.
  CHECK_THROWS(model::ModelError, model::expand(m, model::Settings::parse(""), 1));            // N has no value
  CHECK_THROWS(model::ModelError, model::expand(m, model::Settings::parse("N=0"), 1));         // not positive
  CHECK_THROWS(model::ModelError, model::expand(m, model::Settings::parse("N=-2"), 1));
  CHECK_THROWS(model::ModelError, model::expand(m, model::Settings::parse("N=3/2"), 1));       // not an integer
  CHECK_THROWS(model::ModelError, model::expand(m, model::Settings::parse("N=2,K=1"), 1));     // no such parameter
  CHECK_THROWS(model::ModelError, model::expand(m, model::Settings::parse("N=1"), 1));         // SU(1) has no adjoint
}

void sizes() {
  // eps needs as many indices as the dimension, known only once d is bound.
  const char* eps_text = R"(model epsd
parameter d : integer
group rot : SO(d) role=global
rep V = rot.vector
letter X : boson real rep=(V) weight=1 dagger=+1
letter P : boson real rep=(V) weight=1 dagger=-1
bracket X P = 1
operator L[K: V] even none = eps[K, I, J] X[I] P[J]
)";
  const model::Model m = parse(eps_text, "epsd");
  CHECK(model::expand(m, model::Settings::parse("d=3"), 1).op("L").components.size() == 3);
  CHECK_THROWS(model::ModelError, model::expand(m, model::Settings::parse("d=4"), 1));
  // A tensor component beyond the bound dimension.
  const char* tensor_text = R"(model tens
parameter d : integer
group rot : SO(d) role=global
rep V = rot.vector
tensor e4[I: V] = { [4]: 1 }
letter X : boson real rep=(V) weight=1 dagger=+1
operator O even none = e4[I] X[I]
)";
  const model::Model t = parse(tensor_text, "tens");
  CHECK(model::expand(t, model::Settings::parse("d=5"), 1).op("O").components[0].terms().size() == 1);
  CHECK_THROWS(model::ModelError, model::expand(t, model::Settings::parse("d=3"), 1));
  // Spinor halves exist only for d a multiple of 4.
  const char* half_text = R"(model half
parameter d : integer
group spin : Spin(d) role=global
rep Sp = spin.spinor+
letter psi : fermion real rep=(Sp) weight=1 dagger=+1
bracket psi psi = 1
operator O even none = psi[a] psi[a]
)";
  const model::Model h = parse(half_text, "half");
  const model::ExpandedModel e8 = model::expand(h, model::Settings::parse("d=8"), 1);
  CHECK(e8.components.size() == 8);
  // psi_a psi_a = theta_a theta_a + 1/2: a constant 4.
  CHECK(e8.op("O").components[0] == symbol({term({{}, {}}, q(4))}));
  CHECK_THROWS(model::ModelError, model::expand(h, model::Settings::parse("d=3"), 1));
}

}  // namespace

int main() {
  parse_settings();
  binding();
  sizes();
  return finish("expand_settings");
}
