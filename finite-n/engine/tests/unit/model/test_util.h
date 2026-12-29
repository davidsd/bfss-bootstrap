#pragma once
// Shared helpers of the parser tests: checks, a canonical text of a parsed model, and error expectations.
#include <algorithm>
#include <cstdio>
#include <map>
#include <string>
#include <vector>

#include "model/parse.h"

namespace mqm::model::test {

inline int& failures() {
  static int n = 0;
  return n;
}

#define CHECK(cond)                                                                    \
  do {                                                                                 \
    if (!(cond)) {                                                                     \
      std::fprintf(stderr, "%s:%d: CHECK failed: %s\n", __FILE__, __LINE__, #cond);    \
      ++mqm::model::test::failures();                                                  \
    }                                                                                  \
  } while (0)

#define CHECK_EQ(a, b)                                                                                         \
  do {                                                                                                         \
    const auto va_ = (a);                                                                                      \
    const auto vb_ = (b);                                                                                      \
    if (!(va_ == vb_)) {                                                                                       \
      std::fprintf(stderr, "%s:%d: CHECK_EQ failed: %s == %s\n", __FILE__, __LINE__, #a, #b);                  \
      std::fprintf(stderr, "  left : %s\n  right: %s\n", mqm::model::test::show(va_).c_str(),                  \
                   mqm::model::test::show(vb_).c_str());                                                       \
      ++mqm::model::test::failures();                                                                          \
    }                                                                                                          \
  } while (0)

inline std::string show(const std::string& s) { return s; }
inline std::string show(const char* s) { return s; }
inline std::string show(int v) { return std::to_string(v); }
inline std::string show(long v) { return std::to_string(v); }
inline std::string show(unsigned long v) { return std::to_string(v); }
inline std::string show(bool v) { return v ? "true" : "false"; }

inline int finish(const char* name) {
  if (failures() == 0) {
    std::printf("%s: all checks passed\n", name);
    return 0;
  }
  std::printf("%s: %d checks failed\n", name, failures());
  return 1;
}

inline Model parse(const std::string& text, const std::string& name = "t") { return parse_model(text, "t.model", name); }

// Expects a ModelError at the given place, with the message containing `part`.
inline void expect_error(const std::string& text, int line, int column, const std::string& part,
                         const std::string& name = "t") {
  try {
    (void)parse(text, name);
  } catch (const ModelError& e) {
    const bool ok = e.at().line == line && e.at().column == column && std::string(e.what()).find(part) != std::string::npos;
    if (!ok) {
      std::fprintf(stderr, "expected error %d:%d containing '%s', got %d:%d: %s\n", line, column, part.c_str(), e.at().line,
                   e.at().column, e.what());
      ++failures();
    }
    return;
  }
  std::fprintf(stderr, "expected error %d:%d containing '%s', but the text parsed\n", line, column, part.c_str());
  ++failures();
}

// The line and column of the n-th occurrence of `needle` in `text`.
inline Location place(const std::string& text, const std::string& needle, int nth = 1) {
  std::size_t pos = std::string::npos;
  for (int k = 0; k < nth; ++k) {
    pos = text.find(needle, pos == std::string::npos ? 0 : pos + 1);
    if (pos == std::string::npos) return Location{-1, -1};
  }
  Location at{1, 1};
  for (std::size_t i = 0; i < pos; ++i) {
    if (text[i] == '\n') {
      ++at.line;
      at.column = 1;
    } else {
      ++at.column;
    }
  }
  return at;
}

// Expects a ModelError at the n-th occurrence of `needle`, with the message containing `part`.
inline void expect_at(const std::string& text, const std::string& needle, const std::string& part, int nth = 1,
                      int offset = 0) {
  const Location at = place(text, needle, nth);
  expect_error(text, at.line, at.column + offset, part);
}

// ---- a canonical text of a model (no locations), with letter names optionally renamed, and every list sorted ----

using Rename = std::map<std::string, std::string>;

inline std::string rn(const Rename& r, const std::string& n) {
  auto it = r.find(n);
  return it == r.end() ? n : it->second;
}

inline std::string dump(const Coefficient& c) {
  switch (c.op) {
    case Coefficient::Op::number: return c.number.str();
    case Coefficient::Op::imaginary_unit: return "i";
    case Coefficient::Op::parameter: return c.parameter;
    case Coefficient::Op::add: return "(" + dump(c.args[0]) + "+" + dump(c.args[1]) + ")";
    case Coefficient::Op::sub: return "(" + dump(c.args[0]) + "-" + dump(c.args[1]) + ")";
    case Coefficient::Op::mul: return "(" + dump(c.args[0]) + "*" + dump(c.args[1]) + ")";
    case Coefficient::Op::div: return "(" + dump(c.args[0]) + "/" + dump(c.args[1]) + ")";
    case Coefficient::Op::pow: return "(" + dump(c.args[0]) + "^" + std::to_string(c.exponent) + ")";
    case Coefficient::Op::neg: return "(-" + dump(c.args[0]) + ")";
  }
  return "?";
}

inline std::string dump(const Expression& e, const Rename& r);

inline std::string join(const std::vector<std::string>& v) {
  std::string s;
  for (std::size_t i = 0; i < v.size(); ++i) s += (i ? "," : "") + v[i];
  return s;
}

inline std::string dump(const MatrixProduct& p, const Rename& r) {
  std::string s;
  for (const MatrixFactor& f : p.factors) {
    if (f.kind == MatrixFactor::Kind::commutator) s += "[" + dump(*f.left, r) + "," + dump(*f.right, r) + "]";
    else if (f.kind == MatrixFactor::Kind::dual) s += "Dual[" + join(f.indices) + "]";
    else s += rn(r, f.letter) + "[" + join(f.indices) + "]";
    s += " ";
  }
  return s;
}

inline std::string dump(const Factor& f, const Rename& r) {
  switch (f.kind) {
    case Factor::Kind::letter: return "L:" + rn(r, f.name) + "[" + join(f.indices) + "]";
    case Factor::Kind::op: return "O:" + f.name + "[" + join(f.indices) + "]";
    case Factor::Kind::tensor: return "T:" + f.name + "[" + join(f.indices) + "]" +
                                      (f.spinor_indices.empty() ? "" : "(" + join(f.spinor_indices) + ")");
    case Factor::Kind::trace: return "Tr(" + dump(*f.product, r) + ")";
    case Factor::Kind::line: return "Line(" + dump(*f.product, r) + ")";
    case Factor::Kind::group: return "G{" + dump(*f.inner, r) + "}";
  }
  return "?";
}

inline std::string dump(const Expression& e, const Rename& r) {
  std::string s;
  for (const Term& t : e.terms) {
    s += "<" + dump(t.coefficient);
    for (const Factor& f : t.factors) s += " " + dump(f, r);
    s += ">";
  }
  return s;
}

inline std::string dump(const std::vector<IndexSlot>& v) {
  std::string s;
  for (const IndexSlot& i : v) s += i.index + ":" + i.rep + ",";
  return s;
}

inline std::string dump(const Model& m, const Rename& r = {}) {
  std::vector<std::string> lines;
  lines.push_back("model " + m.name);
  for (const Parameter& p : m.parameters)
    lines.push_back("parameter " + p.name + " " + (p.integer ? "int" : "rat") + " " + (p.default_value ? p.default_value->str() : "-"));
  for (const Group& g : m.groups)
    lines.push_back("group " + g.factor.name + " " + std::to_string(static_cast<int>(g.factor.type)) + " " +
                    std::to_string(g.factor.n) + " " + g.argument_parameter + " " + std::to_string(static_cast<int>(g.factor.role)));
  for (const Rep& x : m.reps)
    lines.push_back("rep " + x.name + " " + x.group + " " + std::to_string(static_cast<int>(x.kind)) + " " +
                    (x.charge ? dump(*x.charge) : "-"));
  for (const Letter& l : m.letters)
    lines.push_back("letter " + rn(r, l.name) + " " + std::to_string(l.fermion) + std::to_string(l.complex) + " " + join(l.reps) + " " +
                    l.weight.str() + " " + std::to_string(l.dagger_sign) + " " + (l.conjugate.empty() ? "-" : rn(r, l.conjugate)));
  for (const Bracket& b : m.brackets) lines.push_back("bracket " + rn(r, b.a) + " " + rn(r, b.b) + " " + dump(b.value));
  for (const Tensor& t : m.tensors) {
    std::string s = "tensor " + t.name + " " + dump(t.slots);
    std::vector<std::string> comps;
    for (const auto& c : t.components) {
      std::string k;
      for (int v : c.first) k += std::to_string(v) + ",";
      comps.push_back(k + "=" + dump(c.second));
    }
    std::sort(comps.begin(), comps.end());
    for (const std::string& c : comps) s += " {" + c + "}";
    if (t.closed_form) s += " = " + dump(*t.closed_form, r);
    lines.push_back(s);
  }
  for (const Operator& o : m.operators)
    lines.push_back("operator " + o.name + " " + dump(o.open) + " " + std::to_string(static_cast<int>(o.parity)) + " " +
                    std::to_string(static_cast<int>(o.hermiticity)) + " = " + dump(o.body, r));
  lines.push_back("hamiltonian " + m.hamiltonian);
  auto names = [&](const char* k, std::vector<std::string> v) {
    std::sort(v.begin(), v.end());
    lines.push_back(std::string(k) + " " + join(v));
  };
  names("supercharges", m.supercharges);
  names("gauge_generators", m.gauge_generators);
  names("global_generators", m.global_generators);
  names("flavour_generators", m.flavour_generators);
  for (const Closure& c : m.closures)
    lines.push_back(std::string("closure ") + (c.anticommutator ? "{" : "[") + c.a + "[" + join(c.a_indices) + "]," + c.b + "[" +
                    join(c.b_indices) + "] = " + dump(c.rhs, r));
  for (const Symmetry& s : m.symmetries) {
    std::string t = "symmetry " + std::to_string(static_cast<int>(s.kind)) + " " + s.name + (s.old ? " old" : "");
    std::vector<std::string> parts;
    for (const auto& x : s.signs) parts.push_back(rn(r, x.first) + ":" + std::to_string(x.second));
    for (const auto& x : s.charges) parts.push_back(rn(r, x.first) + ":" + x.second.str());
    for (const auto& a : s.actions) {
      std::string p = rn(r, a.letter) + ":" + dump(a.coefficient);
      for (const auto& mp : a.maps) p += "*" + mp.map + "(" + mp.rep + ")";
      parts.push_back(p);
    }
    std::sort(parts.begin(), parts.end());
    lines.push_back(t + " " + join(parts));
  }
  for (const Observable& o : m.observables) lines.push_back("observable " + o.name + " = " + dump(o.body, r));
  for (const State& s : m.states) {
    std::string t = "state " + s.name;
    for (const auto& c : s.clauses) t += " {" + c.first + "|" + c.second + "}";
    lines.push_back(t);
  }
  for (const std::string& s : m.scaling) lines.push_back("scaling " + s);
  std::sort(lines.begin(), lines.end());
  std::string out;
  for (const std::string& l : lines) out += l + "\n";
  return out;
}

}  // namespace mqm::model::test
