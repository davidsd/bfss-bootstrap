// plan::encode and plan::decode (docs/FILE_FORMATS.md §11.2): round trips on the model files, on a hand-built plan with
// complex scalars and charge parts, and the rejection of malformed payloads.
#include "support.h"

using namespace mqm;
using namespace mqm::plan_test;

namespace {

void round_trips_on_model_files() {
  struct Case {
    const char* file;
    const char* set;
  };
  for (const Case& c : {Case{"bfss", "N=2"}, Case{"bfss", "N=3"}, Case{"bfss_deformed", "N=2"}, Case{"sym_qm_d6", "N=2"},
                        Case{"ym", "N=2,d=3"}}) {
    for (const plan::SymmetryMode mode : {plan::SymmetryMode::old, plan::SymmetryMode::all}) {
      const plan::Plan p = make(model_text(c.file), c.file, c.set, 5, mode);
      const std::vector<std::byte> bytes = plan::encode(p);
      const plan::Plan q = plan::decode(bytes);
      CHECK(same(p, q));
      CHECK(plan::encode(q) == bytes);   // the encoding is a function of the plan alone
    }
  }
}

void hand_built_plan() {
  plan::Plan p;
  p.model_name = "hand";
  p.state = "s";
  p.level = 7;
  p.mode = plan::SymmetryMode::all;
  p.max_key_weight = exact::Rational(14);
  group::GroupFactor g;
  g.name = "q";
  g.type = group::GroupType::u1;
  g.role = group::Role::flavour;
  p.factors.push_back(g);
  g.name = "so";
  g.type = group::GroupType::spin;
  g.n = 9;
  g.role = group::Role::global;
  p.factors.push_back(g);
  p.restrictions.push_back(group::Restriction{1, {3, 6}});
  plan::PlanLetter a;
  a.name = "a";
  a.fermion = true;
  a.weight = exact::Rational(5, 2);
  a.dagger_sign = -1;
  a.conjugate = 1;
  a.rep.fermion = true;
  group::LetterRep::Part charge;
  charge.factor = 0;
  charge.kind = group::RepKind::charge;
  charge.charge = exact::Rational(-1, 2);
  group::LetterRep::Part spinor;
  spinor.factor = 1;
  spinor.kind = group::RepKind::spinor;
  a.rep.parts = {charge, spinor};
  plan::PlanLetter b = a;
  b.name = "b";
  b.conjugate = 0;
  b.rep.parts[0].charge = exact::Rational(1, 2);
  plan::PlanLetter c;   // no representation at all
  c.name = "c";
  c.weight = exact::Rational(2);
  p.letters = {a, b, c};
  plan::PlanSymmetry s;
  s.name = "complex";
  s.kind = model::Symmetry::Kind::antiunitary;
  s.applied = true;
  s.reason = "a reason, with: punctuation";
  s.action = plan::SectorAction::scalar;
  s.factor = {exact::QI(exact::Rational(1, 2), exact::Rational(-3, 4)), exact::QI::i(), -exact::QI::i()};
  s.reverses_fermions = true;
  p.symmetries.push_back(s);
  s.name = "more";
  s.kind = model::Symmetry::Kind::grading;
  s.applied = false;
  s.factor = {exact::QI(2) + exact::QI::i(), exact::QI(exact::Rational(0), exact::Rational(5, 3)), exact::QI(-7)};
  s.reverses_fermions = false;
  p.symmetries.push_back(s);
  s.name = "M";
  s.kind = model::Symmetry::Kind::u1;
  s.applied = true;
  s.action = plan::SectorAction::charge;
  s.factor.clear();
  s.charge = {exact::Rational(1, 2), exact::Rational(-1, 2), exact::Rational(0)};
  p.symmetries.push_back(s);
  s.name = "other";
  s.kind = model::Symmetry::Kind::charge_conjugation;
  s.action = plan::SectorAction::other;
  s.charge.clear();
  p.symmetries.push_back(s);

  const std::vector<std::byte> bytes = plan::encode(p);
  const plan::Plan q = plan::decode(bytes);
  CHECK(same(p, q));
  CHECK(plan::encode(q) == bytes);
  // The scalar of a content: (1/2 - 3/4 i)^2 (-i)^1 on two a and one c, times (-1)^{n_f (n_f - 1) / 2} for two fermions.
  const exact::QI v = q.scalar(q.symmetries[0], {2, 0, 1});
  const exact::QI expected = -(exact::QI(exact::Rational(1, 2), exact::Rational(-3, 4)).pow(2) * (-exact::QI::i()));
  CHECK(v == expected);
}

std::vector<std::byte> bytes_of(const std::string& s) {
  std::vector<std::byte> out;
  for (const char c : s) out.push_back(static_cast<std::byte>(static_cast<unsigned char>(c)));
  return out;
}

void malformed_payloads_are_rejected() {
  const plan::Plan p = make(model_text("bfss"), "bfss", "N=2", 4, plan::SymmetryMode::old);
  const std::vector<std::byte> good = plan::encode(p);
  CHECK_THROWS(plan::decode({}), std::runtime_error);
  for (const std::size_t cut : {std::size_t{1}, std::size_t{10}, good.size() / 2, good.size() - 1}) {
    std::vector<std::byte> truncated(good.begin(), good.begin() + static_cast<std::ptrdiff_t>(cut));
    CHECK_THROWS(plan::decode(truncated), std::runtime_error);
  }
  std::vector<std::byte> trailing = good;
  trailing.push_back(std::byte{0});
  CHECK_THROWS(plan::decode(trailing), std::runtime_error);
  // A wrong section name, and a damaged header and value.
  std::string text(reinterpret_cast<const char*>(good.data()), good.size());
  const auto replaced = [&](const std::string& from, const std::string& to) {
    std::string t = text;
    const std::size_t at = t.find(from);
    CHECK(at != std::string::npos);
    if (at != std::string::npos) t.replace(at, from.size(), to);
    return bytes_of(t);
  };
  CHECK_THROWS(plan::decode(replaced("factors", "factorz")), std::runtime_error);
  CHECK_THROWS(plan::decode(replaced("symmetries\told", "symmetries\tolder")), std::runtime_error);
  CHECK_THROWS(plan::decode(replaced("\tspin\t9\t", "\tspun\t9\t")), std::runtime_error);
  CHECK_THROWS(plan::decode(replaced("scalar", "scalor")), std::runtime_error);
  CHECK_THROWS(plan::decode(replaced("vector", "vektor")), std::runtime_error);
}

}  // namespace

int main() {
  round_trips_on_model_files();
  hand_built_plan();
  malformed_payloads_are_rejected();
  return finish("plan_codec");
}
