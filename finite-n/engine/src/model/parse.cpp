// The model-file parser and validator (docs/MODEL_FORMAT.md; interface in model/parse.h).
//
// The text is read in five stages:
//   1. lexing, then splitting into statements (section 2: a statement ends at the end of a line unless the line ends
//      inside brackets or with an operator, or the next line starts with + or -);
//   2. every declared name is registered, so that names resolve whatever the order of the statements (section 10.2);
//   3. every statement is read except the bodies of operators, observables, closures, closed-form tensors and
//      symmetries, then the declarations are checked against each other;
//   4. the bodies are read with all declarations known. Index contractions are checked as each term is read;
//   5. cycles among the definitions are refused.
// A malformed file throws ModelError at the first problem found.
#include "model/parse.h"

#include <algorithm>
#include <cctype>
#include <climits>
#include <fstream>
#include <functional>
#include <map>
#include <memory>
#include <optional>
#include <set>
#include <sstream>
#include <stdexcept>

namespace mqm::model {

ModelError::ModelError(std::string file, Location at, const std::string& message)
    : std::runtime_error(file + ":" + std::to_string(at.line) + ":" + std::to_string(at.column) + ": " + message),
      file_(std::move(file)),
      at_(at) {}

namespace {

using exact::Rational;

// ---------------------------------------------------------------------------------------------------------------
// Tokens

enum class T {
  ident, integer, plus, minus, star, slash, caret, lparen, rparen, lbrack, rbrack, lbrace, rbrace,
  comma, colon, equals, dot, semi, other, newline, eof
};

struct Token {
  T kind = T::eof;
  std::string text;
  Location at;
  std::size_t begin = 0, end = 0;   // byte offsets in the file text
};

bool is_alpha(char c) { return std::isalpha(static_cast<unsigned char>(c)) != 0; }
bool is_digit(char c) { return std::isdigit(static_cast<unsigned char>(c)) != 0; }

std::vector<Token> lex(std::string_view s) {
  std::vector<Token> out;
  int line = 1;
  std::size_t line_start = 0, i = 0;
  auto where = [&](std::size_t p) { return Location{line, static_cast<int>(p - line_start) + 1}; };
  while (i < s.size()) {
    const char c = s[i];
    if (c == '\n') {
      out.push_back({T::newline, "\n", where(i), i, i + 1});
      ++i;
      ++line;
      line_start = i;
      continue;
    }
    if (c == ' ' || c == '\t' || c == '\r' || c == '\f' || c == '\v') { ++i; continue; }
    if (c == '#') {
      while (i < s.size() && s[i] != '\n') ++i;
      continue;
    }
    Token t;
    t.at = where(i);
    t.begin = i;
    if (is_alpha(c)) {
      std::size_t j = i;
      while (j < s.size() && (is_alpha(s[j]) || is_digit(s[j]) || s[j] == '_')) ++j;
      t.kind = T::ident;
      t.text = std::string(s.substr(i, j - i));
      i = j;
    } else if (is_digit(c)) {
      std::size_t j = i;
      while (j < s.size() && is_digit(s[j])) ++j;
      t.kind = T::integer;
      t.text = std::string(s.substr(i, j - i));
      i = j;
    } else {
      switch (c) {
        case '+': t.kind = T::plus; break;
        case '-': t.kind = T::minus; break;
        case '*': t.kind = T::star; break;
        case '/': t.kind = T::slash; break;
        case '^': t.kind = T::caret; break;
        case '(': t.kind = T::lparen; break;
        case ')': t.kind = T::rparen; break;
        case '[': t.kind = T::lbrack; break;
        case ']': t.kind = T::rbrack; break;
        case '{': t.kind = T::lbrace; break;
        case '}': t.kind = T::rbrace; break;
        case ',': t.kind = T::comma; break;
        case ':': t.kind = T::colon; break;
        case '=': t.kind = T::equals; break;
        case '.': t.kind = T::dot; break;
        case ';': t.kind = T::semi; break;
        default: t.kind = T::other; break;
      }
      t.text = std::string(1, c);
      ++i;
    }
    t.end = i;
    out.push_back(std::move(t));
  }
  Token e;
  e.kind = T::eof;
  e.at = where(i);
  e.begin = e.end = i;
  out.push_back(std::move(e));
  return out;
}

struct Stmt {
  std::vector<Token> toks;   // newlines inside brackets are kept; ends with an eof token
};

bool continues_after(T k) {
  return k == T::plus || k == T::minus || k == T::star || k == T::slash || k == T::caret || k == T::equals ||
         k == T::comma || k == T::colon;
}

// A `+` or `-` glued to a word, as in `spin.spinor-`, ends the statement; only a free-standing one continues it (section 10.13).
bool spinor_sign_at(const std::vector<Token>& t, std::size_t k) {
  if (t[k].kind != T::plus && t[k].kind != T::minus) return false;
  return k >= 1 && t[k - 1].kind == T::ident && t[k - 1].end == t[k].begin;
}

std::vector<Stmt> split_statements(const std::vector<Token>& all) {
  std::vector<Stmt> out;
  Stmt cur;
  int depth = 0;
  auto finish = [&]() {
    if (cur.toks.empty()) return;
    while (!cur.toks.empty() && cur.toks.back().kind == T::newline) cur.toks.pop_back();
    if (cur.toks.empty()) return;
    const Token& last = cur.toks.back();
    Token e;
    e.kind = T::eof;
    e.at = Location{last.at.line, last.at.column + static_cast<int>(last.end - last.begin)};
    e.begin = e.end = last.end;
    cur.toks.push_back(std::move(e));
    out.push_back(std::move(cur));
    cur = Stmt{};
    depth = 0;
  };
  for (std::size_t i = 0; i < all.size(); ++i) {
    const Token& t = all[i];
    if (t.kind == T::eof) break;
    if (t.kind == T::newline) {
      if (cur.toks.empty()) continue;
      bool cont = depth > 0;
      if (!cont) {
        // the last token of the statement so far
        std::size_t k = cur.toks.size();
        while (k > 0 && cur.toks[k - 1].kind == T::newline) --k;
        if (k > 0 && continues_after(cur.toks[k - 1].kind) && !spinor_sign_at(cur.toks, k - 1)) cont = true;
      }
      if (!cont) {
        std::size_t j = i + 1;
        while (j < all.size() && all[j].kind == T::newline) ++j;
        if (j < all.size() && (all[j].kind == T::plus || all[j].kind == T::minus)) cont = true;
      }
      if (cont) cur.toks.push_back(t);
      else finish();
      continue;
    }
    if (t.kind == T::lparen || t.kind == T::lbrack || t.kind == T::lbrace) ++depth;
    if (t.kind == T::rparen || t.kind == T::rbrack || t.kind == T::rbrace) { if (depth > 0) --depth; }
    cur.toks.push_back(t);
  }
  finish();
  return out;
}

std::string describe(const Token& t) {
  switch (t.kind) {
    case T::eof: return "the end of the statement";
    case T::newline: return "the end of the line";
    default: return "'" + t.text + "'";
  }
}

// A cursor over the tokens of one statement. Newlines are skipped unless asked for.
class Cursor {
 public:
  Cursor(const std::vector<Token>& toks, const std::string& file, bool newlines = false)
      : toks_(&toks), file_(&file), newlines_(newlines) {}

  const Token& peek(std::size_t ahead = 0) const { return (*toks_)[index(ahead)]; }
  const Token& next() {
    const std::size_t i = index(0);
    const Token& t = (*toks_)[i];
    if (t.kind != T::eof) pos_ = i + 1;
    else pos_ = i;
    return t;
  }
  bool at_end() const { return peek().kind == T::eof; }
  bool accept(T k) {
    if (peek().kind != k) return false;
    next();
    return true;
  }
  bool accept_word(const char* w) {
    if (peek().kind == T::ident && peek().text == w) { next(); return true; }
    return false;
  }
  const Token& expect(T k, const std::string& what) {
    if (peek().kind != k) fail(peek().at, "expected " + what + ", found " + describe(peek()));
    return next();
  }
  const Token& expect_ident(const std::string& what) { return expect(T::ident, what); }
  void expect_word(const char* w) {
    if (!(peek().kind == T::ident && peek().text == w))
      fail(peek().at, std::string("expected '") + w + "', found " + describe(peek()));
    next();
  }
  void expect_end() {
    if (!at_end()) fail(peek().at, "unexpected " + describe(peek()));
  }
  std::vector<Token> rest() const {
    std::vector<Token> r(toks_->begin() + static_cast<std::ptrdiff_t>(pos_), toks_->end());
    return r;
  }
  std::size_t position() const { return pos_; }
  [[noreturn]] void fail(Location at, const std::string& msg) const { throw ModelError(*file_, at, msg); }

 private:
  std::size_t index(std::size_t ahead) const {
    std::size_t j = pos_;
    std::size_t k = ahead;
    const std::size_t n = toks_->size();
    while (true) {
      if (j >= n) return n - 1;
      if (!newlines_ && (*toks_)[j].kind == T::newline) { ++j; continue; }
      if (k == 0 || (*toks_)[j].kind == T::eof) return j;
      ++j;
      --k;
    }
  }
  const std::vector<Token>* toks_;
  const std::string* file_;
  bool newlines_;
  std::size_t pos_ = 0;
};

// ---------------------------------------------------------------------------------------------------------------
// Coefficient construction with exact constant folding

using Op = Coefficient::Op;

Coefficient c_num(Rational v, Location at) {
  Coefficient c;
  c.op = Op::number;
  c.number = std::move(v);
  c.at = at;
  return c;
}
bool is_num(const Coefficient& c) { return c.op == Op::number; }

Coefficient c_neg(Coefficient a) {
  if (is_num(a)) {
    a.number = -a.number;
    return a;
  }
  Coefficient c;
  c.op = Op::neg;
  c.at = a.at;
  c.args.push_back(std::move(a));
  return c;
}

// The caller has refused division by a zero constant.
Coefficient c_bin(Op op, Coefficient a, Coefficient b, Location at) {
  if (is_num(a) && is_num(b)) {
    switch (op) {
      case Op::add: a.number += b.number; break;
      case Op::sub: a.number -= b.number; break;
      case Op::mul: a.number *= b.number; break;
      default: a.number /= b.number; break;
    }
    return a;
  }
  Coefficient c;
  c.op = op;
  c.at = at;
  c.args.push_back(std::move(a));
  c.args.push_back(std::move(b));
  return c;
}

Coefficient c_pow(Coefficient a, long e, Location at) {
  if (is_num(a)) {
    a.number = a.number.pow(e);
    return a;
  }
  Coefficient c;
  c.op = Op::pow;
  c.exponent = e;
  c.at = at;
  c.args.push_back(std::move(a));
  return c;
}

bool is_monomial(const Coefficient& c) {
  switch (c.op) {
    case Op::number: case Op::imaginary_unit: case Op::parameter: return true;
    case Op::add: case Op::sub: return false;
    case Op::mul: case Op::div: return is_monomial(c.args[0]) && is_monomial(c.args[1]);
    case Op::pow: case Op::neg: return is_monomial(c.args[0]);
  }
  return false;
}

struct Cplx {
  Rational re, im;
};

// The value of a coefficient with no parameters; empty when it has one, or when it divides by zero.
std::optional<Cplx> const_eval(const Coefficient& c) {
  switch (c.op) {
    case Op::number: return Cplx{c.number, Rational(0)};
    case Op::imaginary_unit: return Cplx{Rational(0), Rational(1)};
    case Op::parameter: return std::nullopt;
    case Op::neg: {
      auto a = const_eval(c.args[0]);
      if (!a) return std::nullopt;
      return Cplx{-a->re, -a->im};
    }
    case Op::add: case Op::sub: case Op::mul: case Op::div: {
      auto a = const_eval(c.args[0]);
      auto b = const_eval(c.args[1]);
      if (!a || !b) return std::nullopt;
      if (c.op == Op::add) return Cplx{a->re + b->re, a->im + b->im};
      if (c.op == Op::sub) return Cplx{a->re - b->re, a->im - b->im};
      if (c.op == Op::mul) return Cplx{a->re * b->re - a->im * b->im, a->re * b->im + a->im * b->re};
      const Rational den = b->re * b->re + b->im * b->im;
      if (den.is_zero()) return std::nullopt;
      return Cplx{(a->re * b->re + a->im * b->im) / den, (a->im * b->re - a->re * b->im) / den};
    }
    case Op::pow: {
      auto a = const_eval(c.args[0]);
      if (!a) return std::nullopt;
      const long n = c.exponent < 0 ? -c.exponent : c.exponent;
      if (n > 64) return std::nullopt;
      Cplx r{Rational(1), Rational(0)};
      for (long k = 0; k < n; ++k) r = Cplx{r.re * a->re - r.im * a->im, r.re * a->im + r.im * a->re};
      if (c.exponent >= 0) return r;
      const Rational den = r.re * r.re + r.im * r.im;
      if (den.is_zero()) return std::nullopt;
      return Cplx{r.re / den, -r.im / den};
    }
  }
  return std::nullopt;
}

bool cplx_equal(const Cplx& a, const Cplx& b) { return a.re == b.re && a.im == b.im; }

// ---------------------------------------------------------------------------------------------------------------
// Names

enum class NK { parameter, group, rep, letter, tensor, op, observable, state };

const char* kind_word(NK k) {
  switch (k) {
    case NK::parameter: return "a parameter";
    case NK::group: return "a group";
    case NK::rep: return "a representation";
    case NK::letter: return "a letter";
    case NK::tensor: return "a tensor";
    case NK::op: return "an operator";
    case NK::observable: return "an observable";
    case NK::state: return "a state";
  }
  return "a name";
}

bool is_primitive(const std::string& n) {
  return n == "delta" || n == "eps" || n == "epshat" || n == "Gamma" || n == "GammaAS" || n == "Omega" ||
         n == "Commutant";
}
bool is_reserved(const std::string& n) {
  return n == "Tr" || n == "Line" || n == "Dual" || n == "i" || n == "identity" || n == "transpose" || is_primitive(n);
}

struct Occ {
  std::string name;
  const Rep* rep = nullptr;   // null for a slot of a primitive tensor, whose representation follows from its uses
  Location at;
};
struct FreeIdx {
  std::string name;
  const Rep* rep = nullptr;
  Location at;
};
using OpenMap = std::vector<FreeIdx>;

struct PrimUse {
  std::string prim;
  std::vector<std::string> idx;   // the first nvec are the bracket indices, the others the spinor indices
  std::vector<Location> locs;
  std::size_t nvec = 0;
  Location at;
};
struct TermAcc {
  std::vector<Occ> occs;
  std::vector<PrimUse> prims;
};

struct IdxTok {
  std::string name;
  Location at;
};

struct Deferred {
  enum class Kind { op_body, tensor_body, observable_body, closure, symmetry } kind = Kind::op_body;
  std::size_t index = 0;   // into the model's vector of that kind
  Location at;
  std::vector<Token> toks;   // after the statement keyword (op_body, tensor_body, observable_body: after '=')
};

bool kind_valid(group::GroupType t, group::RepKind k) {
  using G = group::GroupType;
  using R = group::RepKind;
  switch (k) {
    case R::vector: return t == G::spin || t == G::so;
    case R::spinor: case R::spinor_plus: case R::spinor_minus: return t == G::spin;
    case R::adjoint: return true;
    case R::commutant: return t == G::spin;
    case R::fundamental: case R::antifundamental: return t == G::su || t == G::u || t == G::sp || t == G::so;
    case R::charge: return t == G::u1 || t == G::u;
  }
  return false;
}

bool is_spinor_kind(group::RepKind k) {
  return k == group::RepKind::spinor || k == group::RepKind::spinor_plus || k == group::RepKind::spinor_minus;
}

const char* rep_kind_name(group::RepKind k) {
  switch (k) {
    case group::RepKind::vector: return "vector";
    case group::RepKind::spinor: return "spinor";
    case group::RepKind::spinor_plus: return "spinor+";
    case group::RepKind::spinor_minus: return "spinor-";
    case group::RepKind::adjoint: return "adjoint";
    case group::RepKind::fundamental: return "fundamental";
    case group::RepKind::antifundamental: return "antifundamental";
    case group::RepKind::charge: return "charge";
    case group::RepKind::commutant: return "commutant";
  }
  return "?";
}

// ---------------------------------------------------------------------------------------------------------------
// The parser

class Parser {
 public:
  Parser(std::string_view text, const std::string& file, const std::string& expected)
      : text_(text), file_(file), expected_(expected) {}

  Model run() {
    toks_ = lex(text_);
    stmts_ = split_statements(toks_);
    register_names();
    for (const Stmt& s : stmts_) declaration(s);
    if (!model_seen_) fail(Location{1, 1}, "the file has no `model " + expected_ + "` statement");
    check_declarations();
    for (Deferred& d : deferred_) body(d);
    check_cycles();
    return std::move(m_);
  }

 private:
  // --- errors ---
  [[noreturn]] void fail(Location at, const std::string& msg) const { throw ModelError(file_, at, msg); }

  // --- state ---
  std::string_view text_;
  const std::string& file_;
  const std::string& expected_;
  std::vector<Token> toks_;
  std::vector<Stmt> stmts_;
  Model m_;
  bool model_seen_ = false;
  bool hamiltonian_seen_ = false;
  struct NameEntry {
    NK kind;
    Location at;
  };
  std::map<std::string, NameEntry> names_;
  std::map<std::string, std::size_t> group_ix_, rep_ix_, letter_ix_, tensor_ix_, op_ix_;
  std::set<std::string> params_;
  std::vector<Deferred> deferred_;
  std::map<std::string, std::set<std::string>> deps_;   // definition -> tensors and operators it uses
  std::map<std::string, Location> dep_at_;
  std::set<std::string>* cur_deps_ = nullptr;

  static bool is_keyword(const std::string& w) {
    static const char* const words[] = {"model", "parameter", "group", "rep", "letter", "bracket", "tensor", "operator",
                                        "hamiltonian", "supercharges", "gauge_generators", "global_generators",
                                        "flavour_generators", "closure", "symmetry", "observable", "state", "scaling"};
    for (const char* k : words)
      if (w == k) return true;
    return false;
  }

  // --- stage 2: names ---
  void declare(const Token& name, NK kind) {
    if (is_reserved(name.text)) fail(name.at, "'" + name.text + "' is reserved and cannot name " + std::string(kind_word(kind)));
    auto it = names_.find(name.text);
    if (it != names_.end())
      fail(name.at, "the name '" + name.text + "' is already used for " + kind_word(it->second.kind) + " (line " +
                        std::to_string(it->second.at.line) + ")");
    names_[name.text] = NameEntry{kind, name.at};
  }

  void register_names() {
    for (const Stmt& s : stmts_) {
      const Token& kw = s.toks[0];
      if (kw.kind != T::ident || !is_keyword(kw.text)) fail(kw.at, "unknown statement " + describe(kw));
      if (s.toks.size() < 2 || s.toks[1].kind != T::ident) continue;   // the statement reports its own syntax error
      const Token& name = s.toks[1];
      if (kw.text == "parameter") { declare(name, NK::parameter); params_.insert(name.text); }
      else if (kw.text == "group") declare(name, NK::group);
      else if (kw.text == "rep") declare(name, NK::rep);
      else if (kw.text == "letter") declare(name, NK::letter);
      else if (kw.text == "tensor") declare(name, NK::tensor);
      else if (kw.text == "operator") declare(name, NK::op);
      else if (kw.text == "observable") declare(name, NK::observable);
      else if (kw.text == "state") declare(name, NK::state);
    }
  }

  // --- stage 3: statements ---
  void declaration(const Stmt& s) {
    Cursor c(s.toks, file_);
    const Token kw = c.next();
    const std::string& w = kw.text;
    if (w == "model") stmt_model(c);
    else if (w == "parameter") stmt_parameter(c, kw);
    else if (w == "group") stmt_group(c, kw);
    else if (w == "rep") stmt_rep(c, kw);
    else if (w == "letter") stmt_letter(c, kw);
    else if (w == "bracket") stmt_bracket(c, kw);
    else if (w == "tensor") stmt_tensor(c, kw);
    else if (w == "operator") stmt_operator(c, kw);
    else if (w == "hamiltonian") stmt_hamiltonian(c);
    else if (w == "supercharges") name_list(c, m_.supercharges, "operator");
    else if (w == "gauge_generators") name_list(c, m_.gauge_generators, "operator");
    else if (w == "global_generators") name_list(c, m_.global_generators, "operator");
    else if (w == "flavour_generators") name_list(c, m_.flavour_generators, "operator");
    else if (w == "closure") defer(Deferred::Kind::closure, 0, kw.at, c.rest());
    else if (w == "symmetry") defer(Deferred::Kind::symmetry, 0, kw.at, c.rest());
    else if (w == "observable") stmt_observable(c, kw);
    else if (w == "state") stmt_state(c, kw);
    else if (w == "scaling") stmt_scaling(s, kw);
  }

  void defer(Deferred::Kind k, std::size_t index, Location at, std::vector<Token> toks) {
    Deferred d;
    d.kind = k;
    d.index = index;
    d.at = at;
    d.toks = std::move(toks);
    deferred_.push_back(std::move(d));
  }

  void stmt_model(Cursor& c) {
    if (model_seen_) fail(c.peek().at, "the file has a second `model` statement");
    const Token& n = c.expect_ident("the model name");
    c.expect_end();
    if (n.text != expected_)
      fail(n.at, "the model is named '" + n.text + "', but the name expected here is '" + expected_ + "'");
    model_seen_ = true;
    m_.name = n.text;
  }

  Rational signed_rational(Cursor& c) {
    bool neg = false;
    if (c.accept(T::minus)) neg = true;
    else c.accept(T::plus);
    const Token& p = c.expect(T::integer, "a number");
    Rational v = rational_of(p);
    if (c.peek().kind == T::slash) {
      const Token& sl = c.next();
      const Token& q = c.expect(T::integer, "a number");
      Rational den = rational_of(q);
      if (den.is_zero()) fail(sl.at, "division by zero");
      v /= den;
    }
    return neg ? -v : v;
  }

  Rational rational_of(const Token& t) const {
    try {
      return Rational::parse(t.text);
    } catch (const std::exception&) {
      fail(t.at, "malformed number '" + t.text + "'");
    }
  }

  void stmt_parameter(Cursor& c, const Token& kw) {
    Parameter p;
    p.at = kw.at;
    const Token& n = c.expect_ident("a parameter name");
    p.name = n.text;
    p.at = n.at;
    c.expect(T::colon, "':'");
    const Token& ty = c.expect_ident("'integer' or 'rational'");
    if (ty.text == "integer") p.integer = true;
    else if (ty.text != "rational") fail(ty.at, "a parameter is 'integer' or 'rational', not '" + ty.text + "'");
    if (c.accept(T::equals)) {
      const Token& vt = c.peek();
      Rational v = signed_rational(c);
      if (p.integer && !v.is_integer()) fail(vt.at, "the default value of an integer parameter must be an integer");
      p.default_value = std::move(v);
    }
    c.expect_end();
    m_.parameters.push_back(std::move(p));
  }

  void stmt_group(Cursor& c, const Token&) {
    Group g;
    const Token& n = c.expect_ident("a group name");
    g.at = n.at;
    g.factor.name = n.text;
    c.expect(T::colon, "':'");
    const Token& ty = c.expect_ident("a group type: Spin, SO, SU, U or Sp");
    using G = group::GroupType;
    if (ty.text == "Spin") g.factor.type = G::spin;
    else if (ty.text == "SO") g.factor.type = G::so;
    else if (ty.text == "SU") g.factor.type = G::su;
    else if (ty.text == "U") g.factor.type = G::u;
    else if (ty.text == "Sp") g.factor.type = G::sp;
    else fail(ty.at, "unknown group type '" + ty.text + "' (Spin, SO, SU, U, Sp)");
    c.expect(T::lparen, "'('");
    const Token& arg = c.next();
    if (arg.kind == T::integer) {
      if (arg.text.size() > 6) fail(arg.at, "the group argument is too large");
      const int n_arg = std::stoi(arg.text);
      if (n_arg < 1) fail(arg.at, "the group argument must be a positive integer");
      if (g.factor.type == G::u && n_arg == 1) {
        g.factor.type = G::u1;
        g.factor.n = 0;
      } else {
        g.factor.n = n_arg;
      }
    } else if (arg.kind == T::ident) {
      g.argument_parameter = arg.text;
      g.factor.n = 0;
    } else {
      fail(arg.at, "expected an integer or an integer parameter, found " + describe(arg));
    }
    c.expect(T::rparen, "')'");
    c.expect_word("role");
    c.expect(T::equals, "'='");
    const Token& role = c.expect_ident("'global', 'gauge' or 'flavour'");
    if (role.text == "global") g.factor.role = group::Role::global;
    else if (role.text == "gauge") g.factor.role = group::Role::gauge;
    else if (role.text == "flavour") g.factor.role = group::Role::flavour;
    else fail(role.at, "a role is 'global', 'gauge' or 'flavour', not '" + role.text + "'");
    c.expect_end();
    group_ix_[g.factor.name] = m_.groups.size();
    m_.groups.push_back(std::move(g));
  }

  void stmt_rep(Cursor& c, const Token&) {
    Rep r;
    const Token& n = c.expect_ident("a representation name");
    r.name = n.text;
    r.at = n.at;
    c.expect(T::equals, "'='");
    const Token& g = c.expect_ident("a group name");
    r.group = g.text;
    c.expect(T::dot, "'.'");
    const Token& k = c.expect_ident("a representation kind");
    using R = group::RepKind;
    if (k.text == "vector") r.kind = R::vector;
    else if (k.text == "spinor") {
      r.kind = R::spinor;
      const Token& nx = c.peek();
      if ((nx.kind == T::plus || nx.kind == T::minus) && nx.begin == k.end) {
        r.kind = nx.kind == T::plus ? R::spinor_plus : R::spinor_minus;
        c.next();
      }
    } else if (k.text == "spinor_plus") r.kind = R::spinor_plus;
    else if (k.text == "spinor_minus") r.kind = R::spinor_minus;
    else if (k.text == "adjoint") r.kind = R::adjoint;
    else if (k.text == "fundamental") r.kind = R::fundamental;
    else if (k.text == "antifundamental") r.kind = R::antifundamental;
    else if (k.text == "commutant") r.kind = R::commutant;
    else if (k.text == "charge") {
      r.kind = R::charge;
      c.expect(T::lparen, "'(' after 'charge'");
      r.charge = coef_sum(c, 0);
      c.expect(T::rparen, "')'");
    } else {
      fail(k.at, "unknown representation kind '" + k.text + "'");
    }
    c.expect_end();
    rep_ix_[r.name] = m_.reps.size();
    m_.reps.push_back(std::move(r));
  }

  void stmt_letter(Cursor& c, const Token&) {
    Letter l;
    const Token& n = c.expect_ident("a letter name");
    l.name = n.text;
    l.at = n.at;
    c.expect(T::colon, "':'");
    const Token& st = c.expect_ident("'boson' or 'fermion'");
    if (st.text == "fermion") l.fermion = true;
    else if (st.text != "boson") fail(st.at, "a letter is 'boson' or 'fermion', not '" + st.text + "'");
    const Token& cx = c.expect_ident("'real' or 'complex'");
    if (cx.text == "complex") l.complex = true;
    else if (cx.text != "real") fail(cx.at, "a letter is 'real' or 'complex', not '" + cx.text + "'");
    bool have_rep = false, have_weight = false, have_dagger = false, have_conj = false;
    std::vector<Location> rep_at;
    Location conj_at = n.at;
    while (!c.at_end()) {
      const Token& key = c.expect_ident("rep=, weight=, dagger= or conjugate=");
      c.expect(T::equals, "'='");
      if (key.text == "rep") {
        if (have_rep) fail(key.at, "'rep' given twice");
        have_rep = true;
        c.expect(T::lparen, "'('");
        if (c.peek().kind != T::rparen) {
          while (true) {
            const Token& r = c.expect_ident("a representation name");
            l.reps.push_back(r.text);
            rep_at.push_back(r.at);
            if (!c.accept(T::comma)) break;
          }
        }
        c.expect(T::rparen, "')'");
        rep_locs_[l.name] = rep_at;
      } else if (key.text == "weight") {
        if (have_weight) fail(key.at, "'weight' given twice");
        have_weight = true;
        const Token& vt = c.peek();
        l.weight = signed_rational(c);
        if (l.weight.sign() <= 0) fail(vt.at, "the weight of a letter must be positive");
      } else if (key.text == "dagger") {
        if (have_dagger) fail(key.at, "'dagger' given twice");
        have_dagger = true;
        int sign = 1;
        if (c.accept(T::minus)) sign = -1;
        else c.accept(T::plus);
        const Token& one = c.expect(T::integer, "+1 or -1");
        if (one.text != "1") fail(one.at, "the dagger sign is +1 or -1");
        l.dagger_sign = sign;
      } else if (key.text == "conjugate") {
        if (have_conj) fail(key.at, "'conjugate' given twice");
        have_conj = true;
        conj_at = c.peek().at;
        l.conjugate = c.expect_ident("a letter name").text;
      } else {
        fail(key.at, "unknown letter attribute '" + key.text + "' (rep, weight, dagger, conjugate)");
      }
    }
    if (!have_rep) fail(n.at, "letter '" + l.name + "' has no rep=(...)");
    if (!have_weight) fail(n.at, "letter '" + l.name + "' has no weight=");
    if (!have_dagger) fail(n.at, "letter '" + l.name + "' has no dagger=");
    if (l.complex && !have_conj) fail(n.at, "complex letter '" + l.name + "' has no conjugate=");
    if (!l.complex && have_conj) fail(conj_at, "real letter '" + l.name + "' cannot have a conjugate");
    conj_loc_[l.name] = conj_at;
    letter_ix_[l.name] = m_.letters.size();
    m_.letters.push_back(std::move(l));
  }
  std::map<std::string, std::vector<Location>> rep_locs_;
  std::map<std::string, Location> conj_loc_;

  void stmt_bracket(Cursor& c, const Token& kw) {
    Bracket b;
    b.at = kw.at;
    const Token& a = c.expect_ident("a letter name");
    const Token& bb = c.expect_ident("a letter name");
    b.a = a.text;
    b.b = bb.text;
    c.expect(T::equals, "'='");
    b.value = coef_sum(c, 0);
    c.expect_end();
    bracket_at_.push_back({a.at, bb.at});
    m_.brackets.push_back(std::move(b));
  }
  std::vector<std::pair<Location, Location>> bracket_at_;

  // Reads `[i: R, j: R2]` into slots; the index names must not collide with other names.
  std::vector<IndexSlot> slot_list(Cursor& c, std::vector<Location>& rep_at, std::vector<Location>& idx_at) {
    std::vector<IndexSlot> slots;
    c.expect(T::lbrack, "'['");
    while (true) {
      const Token& i = c.expect_ident("an index name");
      check_index_name(i);
      c.expect(T::colon, "':'");
      const Token& r = c.expect_ident("a representation name");
      for (const IndexSlot& s : slots)
        if (s.index == i.text) fail(i.at, "index '" + i.text + "' is declared twice");
      slots.push_back(IndexSlot{i.text, r.text});
      idx_at.push_back(i.at);
      rep_at.push_back(r.at);
      if (!c.accept(T::comma)) break;
    }
    c.expect(T::rbrack, "']'");
    return slots;
  }

  void check_index_name(const Token& i) const {
    auto it = names_.find(i.text);
    // Section 2 names letters, tensors, operators and parameters; the verified example uses `p` for an observable and an index.
    if (it != names_.end() && (it->second.kind == NK::letter || it->second.kind == NK::tensor ||
                               it->second.kind == NK::op || it->second.kind == NK::parameter))
      fail(i.at, "the index name '" + i.text + "' is also the name of " + kind_word(it->second.kind) +
                     "; index names must be distinct from other names (section 2)");
    if (is_reserved(i.text) && i.text != "i") fail(i.at, "'" + i.text + "' is reserved and cannot be an index name");
  }

  void stmt_tensor(Cursor& c, const Token&) {
    Tensor t;
    const Token& n = c.expect_ident("a tensor name");
    t.name = n.text;
    t.at = n.at;
    std::vector<Location> rep_at, idx_at;
    if (c.peek().kind != T::lbrack) fail(c.peek().at, "a tensor needs its index slots: " + t.name + "[i: R, ...]");
    t.slots = slot_list(c, rep_at, idx_at);
    c.expect(T::equals, "'='");
    tensor_rep_at_[t.name] = rep_at;
    if (c.peek().kind == T::lbrace) {
      c.next();
      std::set<std::vector<int>> seen;
      while (c.peek().kind != T::rbrace) {
        const Location at = c.peek().at;
        c.expect(T::lbrack, "'[' starting a component");
        std::vector<int> tuple;
        while (true) {
          const Token& v = c.expect(T::integer, "a 1-based component index");
          if (v.text.size() > 6 || std::stoi(v.text) < 1) fail(v.at, "component indices are 1-based positive integers");
          tuple.push_back(std::stoi(v.text));
          if (!c.accept(T::comma)) break;
        }
        c.expect(T::rbrack, "']'");
        if (tuple.size() != t.slots.size())
          fail(at, "this component has " + std::to_string(tuple.size()) + " indices, but tensor '" + t.name + "' has " +
                       std::to_string(t.slots.size()) + " slots");
        if (!seen.insert(tuple).second) fail(at, "this component is listed twice");
        c.expect(T::colon, "':'");
        Coefficient v = coef_sum(c, 0);
        t.components.emplace_back(std::move(tuple), std::move(v));
        if (!c.accept(T::comma)) break;
      }
      c.expect(T::rbrace, "'}'");
      c.expect_end();
      tensor_ix_[t.name] = m_.tensors.size();
      m_.tensors.push_back(std::move(t));
    } else {
      tensor_ix_[t.name] = m_.tensors.size();
      const std::size_t ix = m_.tensors.size();
      Location at = t.at;
      m_.tensors.push_back(std::move(t));
      defer(Deferred::Kind::tensor_body, ix, at, c.rest());
    }
  }
  std::map<std::string, std::vector<Location>> tensor_rep_at_;

  void stmt_operator(Cursor& c, const Token&) {
    Operator o;
    const Token& n = c.expect_ident("an operator name");
    o.name = n.text;
    o.at = n.at;
    if (c.peek().kind == T::lbrack) {
      std::vector<Location> rep_at, idx_at;
      o.open = slot_list(c, rep_at, idx_at);
      op_rep_at_[o.name] = rep_at;
    }
    const Token& par = c.expect_ident("'even' or 'odd'");
    if (par.text == "odd") o.parity = Parity::odd;
    else if (par.text != "even") fail(par.at, "an operator is 'even' or 'odd', not '" + par.text + "'");
    const Token& her = c.expect_ident("'hermitian', 'antihermitian' or 'none'");
    if (her.text == "hermitian") o.hermiticity = Hermiticity::hermitian;
    else if (her.text == "antihermitian") o.hermiticity = Hermiticity::antihermitian;
    else if (her.text == "none") o.hermiticity = Hermiticity::none;
    else fail(her.at, "expected 'hermitian', 'antihermitian' or 'none', found '" + her.text + "'");
    c.expect(T::equals, "'='");
    const std::size_t ix = m_.operators.size();
    op_ix_[o.name] = ix;
    const Location at = o.at;
    m_.operators.push_back(std::move(o));
    defer(Deferred::Kind::op_body, ix, at, c.rest());
  }
  std::map<std::string, std::vector<Location>> op_rep_at_;

  void stmt_hamiltonian(Cursor& c) {
    const Token& n = c.expect_ident("an operator name");
    c.expect_end();
    if (hamiltonian_seen_) fail(n.at, "the Hamiltonian is declared twice");
    hamiltonian_seen_ = true;
    m_.hamiltonian = n.text;
    ham_at_ = n.at;
  }
  Location ham_at_;

  void name_list(Cursor& c, std::vector<std::string>& out, const char* what) {
    while (true) {
      const Token& n = c.expect_ident(std::string("an ") + what + " name");
      for (const std::string& o : out)
        if (o == n.text) fail(n.at, "'" + n.text + "' is listed twice");
      out.push_back(n.text);
      role_at_.push_back({n.text, n.at});
      if (!c.accept(T::comma)) break;
    }
    c.expect_end();
  }
  std::vector<std::pair<std::string, Location>> role_at_;

  void stmt_observable(Cursor& c, const Token&) {
    Observable o;
    const Token& n = c.expect_ident("an observable name");
    o.name = n.text;
    o.at = n.at;
    c.expect(T::equals, "'='");
    const std::size_t ix = m_.observables.size();
    const Location at = o.at;
    m_.observables.push_back(std::move(o));
    defer(Deferred::Kind::observable_body, ix, at, c.rest());
  }

  void stmt_state(Cursor& c, const Token&) {
    State st;
    const Token& n = c.expect_ident("a state name");
    st.name = n.text;
    st.at = n.at;
    // the clauses: one per line (or separated by ';'), inside braces
    std::vector<Token> toks = c.rest();
    Cursor lc(toks, file_, true);
    while (lc.peek().kind == T::newline) lc.next();
    lc.expect(T::lbrace, "'{'");
    while (true) {
      while (lc.peek().kind == T::newline || lc.peek().kind == T::semi) lc.next();
      if (lc.peek().kind == T::rbrace) break;
      const Token& key = lc.expect_ident("a clause keyword");
      std::vector<Token> rest_toks;
      int depth = 0;
      while (true) {
        const Token& t = lc.peek();
        if (t.kind == T::eof) lc.fail(t.at, "the state block is not closed with '}'");
        if (depth == 0 && (t.kind == T::newline || t.kind == T::semi || t.kind == T::rbrace)) break;
        if (t.kind == T::lbrace || t.kind == T::lparen || t.kind == T::lbrack) ++depth;
        if (t.kind == T::rbrace || t.kind == T::rparen || t.kind == T::rbrack) --depth;
        rest_toks.push_back(lc.next());
      }
      if (rest_toks.empty()) lc.fail(key.at, "the clause '" + key.text + "' has no arguments");
      const std::string rest(text_.substr(rest_toks.front().begin, rest_toks.back().end - rest_toks.front().begin));
      state_clause_check(key, rest_toks);
      st.clauses.emplace_back(key.text, rest);
    }
    lc.expect(T::rbrace, "'}'");
    while (lc.peek().kind == T::newline) lc.next();
    lc.expect_end();
    m_.states.push_back(std::move(st));
  }

  // `preserved` names operators or tensors, and a stabilizer names tensors; every other clause is read at step 4.
  void state_clause_check(const Token& key, const std::vector<Token>& rest) const {
    if (key.text == "preserved") {
      for (const Token& t : rest) {
        if (t.kind != T::ident) continue;
        auto it = names_.find(t.text);
        if (it == names_.end() || (it->second.kind != NK::op && it->second.kind != NK::tensor))
          fail(t.at, "'" + t.text + "' is not a declared operator or tensor");
      }
    } else if (key.text == "subgroup") {
      for (std::size_t k = 0; k + 1 < rest.size(); ++k) {
        if (rest[k].kind == T::ident && rest[k].text == "stabilizer" && rest[k + 1].kind == T::lparen) {
          for (std::size_t j = k + 2; j < rest.size() && rest[j].kind != T::rparen; ++j) {
            if (rest[j].kind != T::ident) continue;
            auto it = names_.find(rest[j].text);
            if (it == names_.end() || it->second.kind != NK::tensor)
              fail(rest[j].at, "'" + rest[j].text + "' is not a declared tensor");
          }
        }
      }
    }
  }

  void stmt_scaling(const Stmt& s, const Token& kw) {
    std::size_t last = s.toks.size();
    while (last > 0 && (s.toks[last - 1].kind == T::eof || s.toks[last - 1].kind == T::newline)) --last;
    if (last <= 1) fail(kw.at, "the scaling statement is empty");
    std::size_t first = 1;
    while (first < last && s.toks[first].kind == T::newline) ++first;
    m_.scaling.emplace_back(text_.substr(s.toks[first].begin, s.toks[last - 1].end - s.toks[first].begin));
  }

  // --- stage 3b: the declarations against each other ---
  const Rep& rep_named(const std::string& n) const { return m_.reps[rep_ix_.at(n)]; }
  const Letter& letter_named(const std::string& n) const { return m_.letters[letter_ix_.at(n)]; }
  const Group& group_of(const Rep& r) const { return m_.groups[group_ix_.at(r.group)]; }

  void check_declarations() {
    for (const Group& g : m_.groups) {
      if (!g.argument_parameter.empty()) {
        auto it = names_.find(g.argument_parameter);
        if (it == names_.end() || it->second.kind != NK::parameter)
          fail(g.at, "the group argument '" + g.argument_parameter + "' is not a declared parameter");
        for (const Parameter& p : m_.parameters)
          if (p.name == g.argument_parameter && !p.integer)
            fail(g.at, "the group argument '" + p.name + "' must be an integer parameter");
      }
    }
    for (const Rep& r : m_.reps) {
      auto it = group_ix_.find(r.group);
      if (it == group_ix_.end()) fail(r.at, "unknown group '" + r.group + "'");
      if (!kind_valid(m_.groups[it->second].factor.type, r.kind))
        fail(r.at, "the group '" + r.group + "' has no representation of kind " + rep_kind_name(r.kind));
    }
    for (const Letter& l : m_.letters) {
      const std::vector<Location>& locs = rep_locs_.at(l.name);
      for (std::size_t k = 0; k < l.reps.size(); ++k)
        if (!rep_ix_.count(l.reps[k])) fail(locs[k], "unknown representation '" + l.reps[k] + "'");
      if (l.complex) {
        const Location at = conj_loc_.at(l.name);
        auto it = letter_ix_.find(l.conjugate);
        if (it == letter_ix_.end()) fail(at, "unknown conjugate letter '" + l.conjugate + "'");
        const Letter& o = m_.letters[it->second];
        if (o.name == l.name) fail(at, "letter '" + l.name + "' cannot be its own conjugate");
        if (!o.complex) fail(at, "the conjugate '" + o.name + "' of '" + l.name + "' is not a complex letter");
        if (o.conjugate != l.name)
          fail(at, "the conjugate pair is not mutual: '" + o.name + "' names '" + o.conjugate + "' as its conjugate");
        if (o.fermion != l.fermion) fail(at, "'" + l.name + "' and its conjugate '" + o.name + "' differ in statistics");
        if (o.reps.size() != l.reps.size())
          fail(at, "'" + l.name + "' and its conjugate '" + o.name + "' have different numbers of slots");
      }
    }
    // brackets
    std::map<std::pair<std::string, std::string>, std::size_t> seen;
    for (std::size_t k = 0; k < m_.brackets.size(); ++k) {
      const Bracket& b = m_.brackets[k];
      auto la = letter_ix_.find(b.a);
      auto lb = letter_ix_.find(b.b);
      if (la == letter_ix_.end()) fail(bracket_at_[k].first, "unknown letter '" + b.a + "'");
      if (lb == letter_ix_.end()) fail(bracket_at_[k].second, "unknown letter '" + b.b + "'");
      const Letter& A = m_.letters[la->second];
      const Letter& B = m_.letters[lb->second];
      if (A.reps.size() != B.reps.size())
        fail(b.at, "letters '" + A.name + "' and '" + B.name + "' have different numbers of slots, so they cannot be bracketed");
      for (std::size_t s = 0; s < A.reps.size(); ++s)
        if (rep_named(A.reps[s]).group != rep_named(B.reps[s]).group)
          fail(b.at, "slot " + std::to_string(s + 1) + " of '" + A.name + "' and '" + B.name + "' belong to different groups");
      if (!seen.emplace(std::make_pair(b.a, b.b), k).second) fail(b.at, "the bracket '" + b.a + std::string(1, ' ') + b.b + "' is given twice");
      // graded antisymmetry: c(B, A) = -(-1)^(|A||B|) c(A, B)
      const sign_t sgn = (A.fermion && B.fermion) ? 1 : -1;
      auto other = seen.find(std::make_pair(b.b, b.a));
      if (other != seen.end() && b.a != b.b) {
        auto v1 = const_eval(m_.brackets[other->second].value);
        auto v2 = const_eval(b.value);
        if (v1 && v2) {
          Cplx expect{sgn > 0 ? v1->re : -v1->re, sgn > 0 ? v1->im : -v1->im};
          if (!cplx_equal(expect, *v2))
            fail(b.at, "the brackets '" + b.a + std::string(1, ' ') + b.b + "' and '" + b.b + std::string(1, ' ') + b.a + "' contradict graded antisymmetry");
        }
      }
      if (b.a == b.b && sgn < 0) {
        auto v = const_eval(b.value);
        if (v && (!v->re.is_zero() || !v->im.is_zero()))
          fail(b.at, "a bosonic letter has no nonzero bracket with itself (it would contradict antisymmetry)");
      }
    }
    // tensors
    for (const Tensor& t : m_.tensors) {
      const std::vector<Location>& locs = tensor_rep_at_.at(t.name);
      for (std::size_t k = 0; k < t.slots.size(); ++k) {
        auto it = rep_ix_.find(t.slots[k].rep);
        if (it == rep_ix_.end()) fail(locs[k], "unknown representation '" + t.slots[k].rep + "'");
        const group::RepKind kd = m_.reps[it->second].kind;
        if (!t.components.empty() &&
            (kd == group::RepKind::adjoint || is_spinor_kind(kd)))
          fail(t.at, "tensor '" + t.name + "' has a spinor or adjoint slot, so it must be written in closed form (section 10.5)");
      }
    }
    // operators
    for (const Operator& o : m_.operators) {
      auto locs = op_rep_at_.find(o.name);
      for (std::size_t k = 0; k < o.open.size(); ++k)
        if (!rep_ix_.count(o.open[k].rep)) fail(locs->second[k], "unknown representation '" + o.open[k].rep + "'");
    }
    // roles
    if (hamiltonian_seen_) {
      auto it = op_ix_.find(m_.hamiltonian);
      if (it == op_ix_.end()) fail(ham_at_, "unknown operator '" + m_.hamiltonian + "'");
      if (!m_.operators[it->second].open.empty()) fail(ham_at_, "the Hamiltonian '" + m_.hamiltonian + "' must have no open indices");
    }
    for (const auto& r : role_at_)
      if (!op_ix_.count(r.first)) fail(r.second, "unknown operator '" + r.first + "'");
  }
  using sign_t = int;

  // --- representations and contractions ---
  bool same_rep(const Rep& a, const Rep& b) const {
    if (&a == &b) return true;
    if (a.group != b.group || a.kind != b.kind) return false;
    if (a.kind == group::RepKind::charge) {
      if (!a.charge || !b.charge) return false;
      auto ca = const_eval(*a.charge), cb = const_eval(*b.charge);
      return ca && cb && cplx_equal(*ca, *cb);
    }
    return true;
  }
  bool conj_rep(const Rep& a, const Rep& b) const {
    if (a.group != b.group) return false;
    using R = group::RepKind;
    if ((a.kind == R::fundamental && b.kind == R::antifundamental) || (a.kind == R::antifundamental && b.kind == R::fundamental))
      return true;
    if (a.kind == R::charge && b.kind == R::charge && a.charge && b.charge) {
      auto ca = const_eval(*a.charge), cb = const_eval(*b.charge);
      return ca && cb && cplx_equal(*ca, Cplx{-cb->re, -cb->im});
    }
    return false;
  }
  bool needs_conjugate(const Rep& a) const {
    using G = group::GroupType;
    using R = group::RepKind;
    const G t = group_of(a).factor.type;
    return (t == G::su || t == G::u || t == G::u1) &&
           (a.kind == R::fundamental || a.kind == R::antifundamental || a.kind == R::charge);
  }
  bool contractible(const Rep& a, const Rep& b) const {
    return conj_rep(a, b) || (same_rep(a, b) && !needs_conjugate(a));
  }

  // --- stage 4: bodies ---
  void body(Deferred& d) {
    switch (d.kind) {
      case Deferred::Kind::op_body: {
        Operator& o = m_.operators[d.index];
        OpenMap open = open_map(o.open, o.at);
        cur_deps_ = &deps_[o.name];
        dep_at_[o.name] = o.at;
        o.body = read_expression(d.toks, open);
        break;
      }
      case Deferred::Kind::tensor_body: {
        Tensor& t = m_.tensors[d.index];
        OpenMap open = open_map(t.slots, t.at);
        cur_deps_ = &deps_[t.name];
        dep_at_[t.name] = t.at;
        t.closed_form = read_expression(d.toks, open);
        break;
      }
      case Deferred::Kind::observable_body: {
        Observable& o = m_.observables[d.index];
        cur_deps_ = &deps_[o.name];
        o.body = read_expression(d.toks, OpenMap{});
        break;
      }
      case Deferred::Kind::closure: closure(d); break;
      case Deferred::Kind::symmetry: symmetry(d); break;
    }
    cur_deps_ = nullptr;
  }

  OpenMap open_map(const std::vector<IndexSlot>& slots, Location at) const {
    OpenMap open;
    for (const IndexSlot& s : slots) open.push_back(FreeIdx{s.index, &rep_named(s.rep), at});
    return open;
  }

  Expression read_expression(const std::vector<Token>& toks, const OpenMap& open) {
    Cursor c(toks, file_);
    if (c.at_end()) fail(c.peek().at, "expected an expression");
    Expression e = parse_expression(c, &open, nullptr, 0);
    c.expect_end();
    return e;
  }

  // ---- coefficients ----
  bool is_atom_token(const Cursor& c, std::size_t ahead) const {
    const Token& t = c.peek(ahead);
    if (t.kind == T::integer) return true;
    if (t.kind == T::ident) return t.text == "i" || params_.count(t.text) > 0;
    if (t.kind == T::lparen) return !paren_is_group(c, ahead);
    return false;
  }

  bool is_factor_name(const std::string& n) const {
    if (n == "Tr" || n == "Line" || is_primitive(n)) return true;
    auto it = names_.find(n);
    return it != names_.end() &&
           (it->second.kind == NK::letter || it->second.kind == NK::tensor || it->second.kind == NK::op);
  }

  // A parenthesis starts a group of factors when something inside it is a factor, and a coefficient otherwise.
  bool paren_is_group(const Cursor& c, std::size_t ahead) const {
    int depth = 0;
    for (std::size_t k = ahead;; ++k) {
      const Token& t = c.peek(k);
      if (t.kind == T::eof) return false;
      if (t.kind == T::lparen) ++depth;
      else if (t.kind == T::rparen) {
        if (--depth == 0) return false;
      } else if (t.kind == T::lbrack) return true;
      else if (t.kind == T::ident && is_factor_name(t.text)) return true;
    }
  }

  long exponent_of(Cursor& c) {
    bool paren = c.accept(T::lparen);
    bool neg = false;
    if (c.accept(T::minus)) neg = true;
    else c.accept(T::plus);
    const Token& v = c.expect(T::integer, "an integer exponent");
    if (v.text.size() > 4 || std::stol(v.text) > 1000) fail(v.at, "the exponent is too large");
    if (paren) c.expect(T::rparen, "')'");
    const long e = std::stol(v.text);
    return neg ? -e : e;
  }

  Coefficient coef_atom(Cursor& c, int depth) {
    if (depth > 100) fail(c.peek().at, "the coefficient is nested too deeply");
    const Token tk = c.next();
    Coefficient r;
    if (tk.kind == T::integer) {
      r = c_num(rational_of(tk), tk.at);
    } else if (tk.kind == T::ident && tk.text == "i") {
      r.op = Op::imaginary_unit;
      r.at = tk.at;
    } else if (tk.kind == T::ident && params_.count(tk.text)) {
      r.op = Op::parameter;
      r.parameter = tk.text;
      r.at = tk.at;
    } else if (tk.kind == T::ident) {
      fail(tk.at, "unknown name '" + tk.text + "'");
    } else if (tk.kind == T::lparen) {
      r = coef_sum(c, depth + 1);
      c.expect(T::rparen, "')'");
    } else {
      fail(tk.at, "expected a number, 'i', a parameter or '(', found " + describe(tk));
    }
    if (c.peek().kind == T::caret) {
      const Token& cr = c.next();
      const long e = exponent_of(c);
      if (e < 0 && !is_monomial(r)) fail(cr.at, "a negative power is allowed only for a monomial (section 10.1)");
      if (e < 0 && is_num(r) && r.number.is_zero()) fail(cr.at, "division by zero");
      r = c_pow(std::move(r), e, cr.at);
    }
    return r;
  }

  Coefficient coef_atom_signed(Cursor& c, int depth) {
    if (c.accept(T::minus)) return c_neg(coef_atom(c, depth));
    c.accept(T::plus);
    return coef_atom(c, depth);
  }

  // numbers, i, parameters, juxtaposition, '*', '/' and '^' (section 10.1): no sums outside parentheses
  Coefficient coef_seq(Cursor& c, int depth) {
    Coefficient acc = coef_atom(c, depth);
    while (true) {
      const Token& t = c.peek();
      if (t.kind == T::star) {
        const bool more = is_atom_token(c, 1) || c.peek(1).kind == T::minus;
        c.next();
        if (!more) break;   // '*' separating the coefficient from what follows
        acc = c_bin(Op::mul, std::move(acc), coef_atom_signed(c, depth), t.at);
      } else if (t.kind == T::slash) {
        c.next();
        const Token& dt = c.peek();
        Coefficient den = coef_atom_signed(c, depth);
        if (!is_monomial(den)) fail(dt.at, "division is allowed only by a monomial (section 10.1)");
        if (is_num(den) && den.number.is_zero()) fail(t.at, "division by zero");
        acc = c_bin(Op::div, std::move(acc), std::move(den), t.at);
      } else if (is_atom_token(c, 0)) {
        acc = c_bin(Op::mul, std::move(acc), coef_atom(c, depth), t.at);
      } else {
        break;
      }
    }
    return acc;
  }

  Coefficient coef_sum(Cursor& c, int depth) {
    bool neg = false;
    if (c.accept(T::minus)) neg = true;
    else c.accept(T::plus);
    Coefficient acc = coef_seq(c, depth);
    if (neg) acc = c_neg(std::move(acc));
    while (c.peek().kind == T::plus || c.peek().kind == T::minus) {
      const Token& op = c.next();
      Coefficient rhs = coef_seq(c, depth);
      acc = c_bin(op.kind == T::plus ? Op::add : Op::sub, std::move(acc), std::move(rhs), op.at);
    }
    return acc;
  }

  // ---- expressions ----
  Expression parse_expression(Cursor& c, const OpenMap* open, OpenMap* free_out, int depth) {
    if (depth > 100) fail(c.peek().at, "the expression is nested too deeply");
    Expression e;
    OpenMap agreed;
    bool have_free = false;
    bool first = true;
    while (true) {
      int sign = 1;
      const Token& tk = c.peek();
      if (tk.kind == T::plus) c.next();
      else if (tk.kind == T::minus) { c.next(); sign = -1; }
      else if (!first) break;
      first = false;
      OpenMap tfree;
      bool exempt = false;
      Term t = parse_term(c, sign, open, tfree, exempt, depth);
      if (!exempt && !open) {
        if (!have_free) {
          agreed = tfree;
          have_free = true;
        } else {
          bool same = agreed.size() == tfree.size();
          for (std::size_t k = 0; same && k < agreed.size(); ++k) {
            bool found = false;
            for (const FreeIdx& f : tfree)
              if (f.name == agreed[k].name) {
                found = true;
                if (!agreed[k].rep) agreed[k].rep = f.rep;
              }
            same = found;
          }
          if (!same) fail(t.at, "the terms of this sum do not have the same open indices");
        }
      }
      e.terms.push_back(std::move(t));
    }
    if (free_out) *free_out = agreed;
    return e;
  }

  bool factor_start(const Cursor& c) const {
    const Token& t = c.peek();
    if (t.kind == T::lparen) return true;
    if (t.kind == T::ident) return is_factor_name(t.text);
    return false;
  }

  Term parse_term(Cursor& c, int sign, const OpenMap* open, OpenMap& free, bool& exempt, int depth) {
    Term t;
    t.at = c.peek().at;
    TermAcc acc;
    Coefficient coef = c_num(Rational(1), t.at);
    bool has_coef = false;
    if (is_atom_token(c, 0)) {
      coef = coef_seq(c, 0);
      has_coef = true;
    }
    while (factor_start(c)) {
      t.factors.push_back(parse_factor(c, acc, depth));
      if (c.peek().kind == T::star) {   // an explicit product sign between factors
        c.next();
        if (!factor_start(c)) fail(c.peek().at, "expected a factor after '*', found " + describe(c.peek()));
      }
    }
    const Token& nx = c.peek();
    if (nx.kind == T::ident && !(nx.text == "i" || params_.count(nx.text))) fail(nx.at, "unknown name '" + nx.text + "'");
    if (!has_coef && t.factors.empty()) fail(c.peek().at, "expected a term, found " + describe(c.peek()));
    if (nx.kind == T::integer || (nx.kind == T::ident && (nx.text == "i" || params_.count(nx.text))))
      fail(nx.at, "a coefficient must come before the factors of a term (section 10.1)");
    if (sign < 0) coef = c_neg(std::move(coef));
    t.coefficient = std::move(coef);
    exempt = is_num(t.coefficient) && t.coefficient.number.is_zero();
    if (!exempt) finish_term(acc, open, t.at, free);
    return t;
  }

  std::vector<IdxTok> index_list(Cursor& c) {
    std::vector<IdxTok> out;
    c.expect(T::lbrack, "'['");
    while (true) {
      const Token& i = c.expect_ident("an index name");
      check_index_name(i);
      out.push_back(IdxTok{i.text, i.at});
      if (!c.accept(T::comma)) break;
    }
    c.expect(T::rbrack, "']'");
    return out;
  }
  std::vector<IdxTok> paren_index_list(Cursor& c) {
    std::vector<IdxTok> out;
    c.expect(T::lparen, "'('");
    while (true) {
      const Token& i = c.expect_ident("an index name");
      check_index_name(i);
      out.push_back(IdxTok{i.text, i.at});
      if (!c.accept(T::comma)) break;
    }
    c.expect(T::rparen, "')'");
    return out;
  }

  void note_use(const std::string& name) {
    if (cur_deps_) cur_deps_->insert(name);
  }

  Factor parse_factor(Cursor& c, TermAcc& acc, int depth) {
    const Token tk = c.peek();
    Factor f;
    f.at = tk.at;
    if (tk.kind == T::lparen) {
      c.next();
      OpenMap inner;
      auto e = std::make_shared<Expression>(parse_expression(c, nullptr, &inner, depth + 1));
      c.expect(T::rparen, "')'");
      f.kind = Factor::Kind::group;
      f.inner = e;
      for (const FreeIdx& fi : inner) acc.occs.push_back(Occ{fi.name, fi.rep, fi.at});
      return f;
    }
    const std::string& name = tk.text;
    if (name == "Tr" || name == "Line") {
      c.next();
      c.expect(T::lparen, "'('");
      const bool line = name == "Line";
      f.kind = line ? Factor::Kind::line : Factor::Kind::trace;
      f.name = name;
      f.product = matrix_product(c, acc, line, depth + 1);
      c.expect(T::rparen, "')'");
      return f;
    }
    auto lit = letter_ix_.find(name);
    auto oit = op_ix_.find(name);
    if (lit != letter_ix_.end() || oit != op_ix_.end()) {
      c.next();
      const bool is_letter = lit != letter_ix_.end();
      std::vector<IdxTok> idx;
      if (c.peek().kind == T::lbrack) idx = index_list(c);
      std::vector<const Rep*> reps;
      if (is_letter) {
        for (const std::string& r : letter_named(name).reps) reps.push_back(&rep_named(r));
      } else {
        for (const IndexSlot& s : m_.operators[oit->second].open) reps.push_back(&rep_named(s.rep));
        note_use(name);
      }
      if (idx.size() != reps.size())
        fail(tk.at, std::string(is_letter ? "letter '" : "operator '") + name + "' has " + std::to_string(reps.size()) +
                        " index slots, but " + std::to_string(idx.size()) + " indices are written");
      for (std::size_t k = 0; k < idx.size(); ++k) {
        acc.occs.push_back(Occ{idx[k].name, reps[k], idx[k].at});
        f.indices.push_back(idx[k].name);
      }
      f.kind = is_letter ? Factor::Kind::letter : Factor::Kind::op;
      f.name = name;
      return f;
    }
    auto tit = tensor_ix_.find(name);
    if (tit != tensor_ix_.end()) {
      c.next();
      const Tensor& tn = m_.tensors[tit->second];
      std::vector<IdxTok> idx, sp;
      if (c.peek().kind == T::lbrack) idx = index_list(c);
      if (idx.size() < tn.slots.size() && c.peek().kind == T::lparen) sp = paren_index_list(c);
      if (idx.size() + sp.size() != tn.slots.size())
        fail(tk.at, "tensor '" + name + "' has " + std::to_string(tn.slots.size()) + " index slots, but " +
                        std::to_string(idx.size() + sp.size()) + " indices are written");
      std::size_t k = 0;
      for (const IdxTok& i : idx) {
        acc.occs.push_back(Occ{i.name, &rep_named(tn.slots[k++].rep), i.at});
        f.indices.push_back(i.name);
      }
      for (const IdxTok& i : sp) {
        acc.occs.push_back(Occ{i.name, &rep_named(tn.slots[k++].rep), i.at});
        f.spinor_indices.push_back(i.name);
      }
      note_use(name);
      f.kind = Factor::Kind::tensor;
      f.name = name;
      return f;
    }
    if (is_primitive(name)) {
      c.next();
      std::vector<IdxTok> idx, sp;
      if (c.peek().kind == T::lbrack) idx = index_list(c);
      const bool wants_spinors = name == "Gamma" || name == "GammaAS" || name == "Commutant";
      if (wants_spinors && c.peek().kind == T::lparen) sp = paren_index_list(c);
      bool ok = false;
      std::string need;
      if (name == "delta") { ok = idx.size() == 2 && sp.empty(); need = "delta[i, j]"; }
      else if (name == "eps") { ok = idx.size() >= 2 && sp.empty(); need = "eps[i, j, ...] with one index per dimension"; }
      else if (name == "epshat") { ok = idx.size() == 3 && sp.empty(); need = "epshat[a, b, c]"; }
      else if (name == "Omega") { ok = idx.size() == 2 && sp.empty(); need = "Omega[p, q]"; }
      else if (name == "Gamma") { ok = idx.size() == 1 && sp.size() == 2; need = "Gamma[I](p, q)"; }
      else if (name == "Commutant") { ok = idx.size() == 1 && sp.size() == 2; need = "Commutant[r](p, q)"; }
      else { ok = idx.size() >= 1 && sp.size() == 2; need = "GammaAS[I, J, ...](p, q)"; }
      if (!ok) fail(tk.at, "'" + name + "' is written " + need);
      PrimUse pu;
      pu.prim = name;
      pu.nvec = idx.size();
      pu.at = tk.at;
      for (const IdxTok& i : idx) {
        acc.occs.push_back(Occ{i.name, nullptr, i.at});
        f.indices.push_back(i.name);
        pu.idx.push_back(i.name);
        pu.locs.push_back(i.at);
      }
      for (const IdxTok& i : sp) {
        acc.occs.push_back(Occ{i.name, nullptr, i.at});
        f.spinor_indices.push_back(i.name);
        pu.idx.push_back(i.name);
        pu.locs.push_back(i.at);
      }
      acc.prims.push_back(std::move(pu));
      f.kind = Factor::Kind::tensor;
      f.name = name;
      return f;
    }
    fail(tk.at, "unknown name '" + name + "'");
  }

  // The adjoint representation of the gauge group, for Dual[a].
  const Rep* gauge_adjoint(Location at) const {
    const Rep* found = nullptr;
    for (const Rep& r : m_.reps) {
      if (r.kind != group::RepKind::adjoint || group_of(r).factor.role != group::Role::gauge) continue;
      if (found && found->group != r.group) fail(at, "Dual is ambiguous: several gauge groups have an adjoint representation");
      if (!found) found = &r;
    }
    if (!found) fail(at, "Dual needs an adjoint representation of the gauge group");
    return found;
  }

  // The gauge slot of a letter used in matrix notation: its only slot of a gauge-role group of the wanted kind.
  std::size_t gauge_slot(const Letter& l, bool fundamental, Location at) const {
    std::size_t found = l.reps.size();
    int count = 0;
    for (std::size_t k = 0; k < l.reps.size(); ++k) {
      const Rep& r = rep_named(l.reps[k]);
      if (group_of(r).factor.role != group::Role::gauge) continue;
      const bool ok = fundamental ? (r.kind == group::RepKind::fundamental || r.kind == group::RepKind::antifundamental)
                                  : r.kind == group::RepKind::adjoint;
      if (ok) {
        found = k;
        ++count;
      }
    }
    if (count == 0)
      fail(at, "letter '" + l.name + "' has no " + (fundamental ? "fundamental" : "adjoint") +
                   " slot of a gauge group, so it cannot appear here in matrix notation");
    if (count > 1) fail(at, "letter '" + l.name + "' has several gauge slots, so its matrix is ambiguous");
    return found;
  }

  struct RawLetter {
    const Letter* letter = nullptr;
    bool dual = false;
    std::vector<IdxTok> idx;
    Location at;
  };

  std::shared_ptr<const MatrixProduct> matrix_product(Cursor& c, TermAcc& acc, bool line, int depth) {
    if (depth > 100) fail(c.peek().at, "the matrix product is nested too deeply");
    auto prod = std::make_shared<MatrixProduct>();
    std::vector<RawLetter> raws;   // parallel to prod->factors; letter == nullptr for a commutator
    while (true) {
      const Token& tk = c.peek();
      if (tk.kind == T::lbrack) {
        c.next();
        MatrixFactor mf;
        mf.kind = MatrixFactor::Kind::commutator;
        mf.at = tk.at;
        mf.left = matrix_product(c, acc, false, depth + 1);
        c.expect(T::comma, "','");
        mf.right = matrix_product(c, acc, false, depth + 1);
        c.expect(T::rbrack, "']'");
        prod->factors.push_back(std::move(mf));
        raws.push_back(RawLetter{});
      } else if (tk.kind == T::ident && tk.text == "Dual") {
        c.next();
        MatrixFactor mf;
        mf.kind = MatrixFactor::Kind::dual;
        mf.at = tk.at;
        RawLetter rl;
        rl.dual = true;
        rl.at = tk.at;
        if (c.peek().kind != T::lbrack) fail(c.peek().at, "Dual takes its adjoint index: Dual[a]");
        rl.idx = index_list(c);
        if (rl.idx.size() != 1) fail(tk.at, "Dual takes exactly one adjoint index");
        mf.indices.push_back(rl.idx[0].name);
        prod->factors.push_back(std::move(mf));
        raws.push_back(std::move(rl));
      } else if (tk.kind == T::ident && letter_ix_.count(tk.text)) {
        c.next();
        MatrixFactor mf;
        mf.at = tk.at;
        mf.letter = tk.text;
        RawLetter rl;
        rl.letter = &letter_named(tk.text);
        rl.at = tk.at;
        if (c.peek().kind == T::lbrack) rl.idx = index_list(c);
        for (const IdxTok& i : rl.idx) mf.indices.push_back(i.name);
        prod->factors.push_back(std::move(mf));
        raws.push_back(std::move(rl));
      } else if (tk.kind == T::ident && is_factor_name(tk.text)) {
        fail(tk.at, "'" + tk.text + "' is not a letter, so it cannot be a matrix entry");
      } else {
        break;
      }
    }
    if (prod->factors.empty()) fail(c.peek().at, "expected a letter or a commutator, found " + describe(c.peek()));
    if (line && prod->factors.size() < 2) fail(c.peek().at, "a line needs at least two letters");
    for (std::size_t p = 0; p < raws.size(); ++p) {
      const RawLetter& rl = raws[p];
      if (rl.dual) {
        if (line && (p == 0 || p + 1 == raws.size()))
          fail(rl.at, "a line starts and ends with a fundamental or antifundamental letter, not Dual");
        acc.occs.push_back(Occ{rl.idx[0].name, gauge_adjoint(rl.at), rl.idx[0].at});
        continue;
      }
      if (!rl.letter) {
        if (line && (p == 0 || p + 1 == raws.size()))
          fail(prod->factors[p].at, "a line starts and ends with a fundamental or antifundamental letter");
        continue;
      }
      const bool fundamental = line && (p == 0 || p + 1 == raws.size());
      const std::size_t gs = gauge_slot(*rl.letter, fundamental, rl.at);
      if (rl.idx.size() + 1 != rl.letter->reps.size())
        fail(rl.at, "in matrix notation letter '" + rl.letter->name + "' takes " + std::to_string(rl.letter->reps.size() - 1) +
                        " indices (its gauge index is implicit), but " + std::to_string(rl.idx.size()) + " are written");
      std::size_t j = 0;
      for (std::size_t k = 0; k < rl.letter->reps.size(); ++k) {
        if (k == gs) continue;
        acc.occs.push_back(Occ{rl.idx[j].name, &rep_named(rl.letter->reps[k]), rl.idx[j].at});
        ++j;
      }
    }
    return prod;
  }

  // Checks the index uses of one term and returns its free indices.
  void finish_term(const TermAcc& acc, const OpenMap* open, Location term_at, OpenMap& free) {
    std::map<std::string, int> count;
    std::map<std::string, const Rep*> repof;
    std::map<std::string, Location> second;
    for (const Occ& o : acc.occs) {
      const int n = ++count[o.name];
      if (n >= 3) fail(o.at, "index '" + o.name + "' appears three times in one term");
      auto it = repof.find(o.name);
      if (n == 2) {
        second[o.name] = o.at;
        if (it != repof.end() && it->second && o.rep && !contractible(*it->second, *o.rep))
          fail(o.at, "index '" + o.name + "' contracts representation '" + it->second->name + "' with '" + o.rep->name +
                         "', which cannot be contracted");
      }
      if (it == repof.end() || !it->second) repof[o.name] = o.rep;
    }
    free.clear();
    for (const Occ& o : acc.occs) {
      if (count[o.name] != 1) continue;
      if (open) {
        bool found = false;
        for (const FreeIdx& f : *open) found = found || f.name == o.name;
        if (!found) fail(o.at, "index '" + o.name + "' appears once, so it must be an open index (section 4)");
      }
      free.push_back(FreeIdx{o.name, repof[o.name], o.at});
    }
    if (open) {
      for (const FreeIdx& f : *open) {
        const int n = count.count(f.name) ? count[f.name] : 0;
        if (n == 0) fail(term_at, "the open index '" + f.name + "' does not appear in this term");
        if (n == 2) fail(second[f.name], "the open index '" + f.name + "' is also contracted");
        const Rep*& r = repof[f.name];
        if (r && f.rep && !same_rep(*r, *f.rep) && !conj_rep(*r, *f.rep))
          fail(free_loc(free, f.name), "index '" + f.name + "' has representation '" + r->name + "' here, but '" + f.rep->name +
                                          "' in the open indices");
        if (!r) r = f.rep;
      }
    }
    for (const PrimUse& pu : acc.prims) check_primitive(pu, repof);
  }

  static Location free_loc(const OpenMap& free, const std::string& n) {
    for (const FreeIdx& f : free)
      if (f.name == n) return f.at;
    return Location{};
  }

  void check_primitive(const PrimUse& pu, const std::map<std::string, const Rep*>& repof) {
    auto R = [&](std::size_t k) -> const Rep* {
      auto it = repof.find(pu.idx[k]);
      return it == repof.end() ? nullptr : it->second;
    };
    const std::string& p = pu.prim;
    if (p == "delta") {
      const Rep* a = R(0);
      const Rep* b = R(1);
      if (a && b && !contractible(*a, *b))
        fail(pu.locs[1], "'delta' pairs representation '" + a->name + "' with '" + b->name + "', which cannot be contracted");
    } else if (p == "eps" || p == "epshat" || p == "Omega") {
      const Rep* first = nullptr;
      for (std::size_t k = 0; k < pu.idx.size(); ++k) {
        const Rep* r = R(k);
        if (!r) continue;
        if (!first) first = r;
        else if (!same_rep(*first, *r))
          fail(pu.locs[k], "all indices of '" + p + "' must be in one representation, but '" + pu.idx[k] + "' is in '" +
                               r->name + "' and an earlier one in '" + first->name + "'");
      }
    } else {
      const Rep* vec = nullptr;
      for (std::size_t k = 0; k < pu.idx.size(); ++k) {
        const Rep* r = R(k);
        if (!r) continue;
        if (k < pu.nvec) {
          const group::RepKind want = p == "Commutant" ? group::RepKind::commutant : group::RepKind::vector;
          if (r->kind != want || group_of(*r).factor.type != group::GroupType::spin)
            fail(pu.locs[k], "index '" + pu.idx[k] + "' of '" + p + "' must be a " + rep_kind_name(want) +
                                 " index of a Spin group, not '" + r->name + "'");
          if (vec && !same_rep(*vec, *r))
            fail(pu.locs[k], "the vector indices of '" + p + "' must be in one representation");
          if (!vec) vec = r;
        }
      }
      for (std::size_t k = pu.nvec; k < pu.idx.size(); ++k) {
        const Rep* r = R(k);
        if (!r) continue;
        if (!is_spinor_kind(r->kind))
          fail(pu.locs[k], "index '" + pu.idx[k] + "' of '" + p + "' must be a spinor, not '" + r->name + "'");
        if (vec && r->group != vec->group)
          fail(pu.locs[k], "the spinor and vector indices of '" + p + "' must belong to one Spin group");
      }
    }
  }

  // --- closures ---
  void closure(Deferred& d) {
    Cursor c(d.toks, file_);
    Closure cl;
    cl.at = d.at;
    const Token& open = c.next();
    if (open.kind != T::lbrace && open.kind != T::lbrack) fail(open.at, "expected '{' or '[' after 'closure'");
    cl.anticommutator = open.kind == T::lbrace;
    std::vector<Occ> occs;
    auto operand = [&](std::string& name, std::vector<std::string>& idx_names) {
      const Token& n = c.expect_ident("an operator name");
      auto it = op_ix_.find(n.text);
      if (it == op_ix_.end()) fail(n.at, "unknown operator '" + n.text + "' in a closure relation");
      name = n.text;
      std::vector<IdxTok> idx;
      if (c.peek().kind == T::lbrack) idx = index_list(c);
      const Operator& o = m_.operators[it->second];
      if (idx.size() != o.open.size())
        fail(n.at, "operator '" + o.name + "' has " + std::to_string(o.open.size()) + " open indices, but " +
                       std::to_string(idx.size()) + " are written");
      for (std::size_t k = 0; k < idx.size(); ++k) {
        occs.push_back(Occ{idx[k].name, &rep_named(o.open[k].rep), idx[k].at});
        idx_names.push_back(idx[k].name);
      }
    };
    operand(cl.a, cl.a_indices);
    c.expect(T::comma, "','");
    operand(cl.b, cl.b_indices);
    c.expect(cl.anticommutator ? T::rbrace : T::rbrack, cl.anticommutator ? "'}'" : "']'");
    c.expect(T::equals, "'='");
    // the free indices of the left side
    std::map<std::string, int> count;
    std::map<std::string, const Rep*> repof;
    for (const Occ& o : occs) {
      const int n = ++count[o.name];
      if (n >= 3) fail(o.at, "index '" + o.name + "' appears three times on the left side");
      if (n == 2 && !contractible(*repof[o.name], *o.rep))
        fail(o.at, "index '" + o.name + "' contracts representation '" + repof[o.name]->name + "' with '" + o.rep->name + "'");
      if (n == 1) repof[o.name] = o.rep;
    }
    OpenMap lhs_open;
    for (const Occ& o : occs)
      if (count[o.name] == 1) lhs_open.push_back(FreeIdx{o.name, o.rep, o.at});
    if (c.at_end()) fail(c.peek().at, "expected an expression");
    cl.rhs = parse_expression(c, &lhs_open, nullptr, 0);
    c.expect_end();
    m_.closures.push_back(std::move(cl));
  }

  // --- symmetries ---
  Symmetry::Action action(Cursor& c) {
    Symmetry::Action a;
    const Token& ln = c.expect_ident("a letter name");
    if (!letter_ix_.count(ln.text)) fail(ln.at, "unknown letter '" + ln.text + "'");
    const Letter& l = letter_named(ln.text);
    a.letter = ln.text;
    c.expect(T::colon, "':'");
    bool neg = false;
    if (c.accept(T::minus)) neg = true;
    else c.accept(T::plus);
    Coefficient coef = c_num(Rational(1), c.peek().at);
    if (is_atom_token(c, 0)) coef = coef_seq(c, 0);
    if (neg) coef = c_neg(std::move(coef));
    a.coefficient = std::move(coef);
    while (true) {
      c.accept(T::star);
      const Token& mt = c.peek();
      if (mt.kind != T::ident) break;
      const std::string& mn = mt.text;
      const bool known = mn == "identity" || mn == "delta" || mn == "transpose" || mn == "Omega" || tensor_ix_.count(mn) > 0;
      if (!known) fail(mt.at, "'" + mn + "' is not a map: identity, delta, transpose, or a tensor with two indices");
      c.next();
      Symmetry::SlotMap sm;
      sm.map = mn;
      if (c.peek().kind == T::lparen) {
        c.next();
        const Token& rt = c.expect_ident("a representation name");
        auto rit = rep_ix_.find(rt.text);
        if (rit == rep_ix_.end()) fail(rt.at, "unknown representation '" + rt.text + "'");
        int slots = 0;
        for (const std::string& r : l.reps)
          if (r == rt.text) ++slots;
        if (slots == 0) fail(rt.at, "letter '" + l.name + "' has no slot in representation '" + rt.text + "'");
        if (slots > 1) fail(rt.at, "letter '" + l.name + "' has several slots in representation '" + rt.text + "'");
        sm.rep = rt.text;
        c.expect(T::rparen, "')'");
      } else if (mn != "transpose") {
        fail(c.peek().at, "the map '" + mn + "' needs the representation of the slot it acts on: " + mn + "(REP)");
      }
      if (mn != "identity" && mn != "delta" && mn != "transpose") {
        if (mn == "Omega") {
        } else if (m_.tensors[tensor_ix_.at(mn)].slots.size() != 2) {
          fail(mt.at, "the map '" + mn + "' must be a tensor with two indices");
        }
      }
      a.maps.push_back(std::move(sm));
    }
    return a;
  }

  std::vector<Symmetry::Action> action_block(Cursor& c) {
    std::vector<Symmetry::Action> out;
    c.expect(T::lbrace, "'{'");
    std::set<std::string> seen;
    while (c.peek().kind != T::rbrace) {
      const Location at = c.peek().at;
      Symmetry::Action a = action(c);
      if (!seen.insert(a.letter).second) fail(at, "letter '" + a.letter + "' is listed twice");
      out.push_back(std::move(a));
      if (!c.accept(T::comma)) break;
    }
    c.expect(T::rbrace, "'}'");
    return out;
  }

  void symmetry(Deferred& d) {
    // `old` (section 10.12): a free-standing word outside brackets after the kind and, where there is one, the name
    bool old = false;
    {
      std::size_t logical = 0;
      int depth = 0;
      std::size_t name_at = 0;   // logical position of the symmetry name, 0 when the kind has none
      for (std::size_t k = 0; k < d.toks.size(); ++k) {
        const Token& t = d.toks[k];
        if (t.kind == T::newline || t.kind == T::eof) continue;
        if (t.kind == T::lparen || t.kind == T::lbrace || t.kind == T::lbrack) ++depth;
        if (t.kind == T::rparen || t.kind == T::rbrace || t.kind == T::rbrack) --depth;
        if (logical == 0 && (t.text == "grading" || t.text == "u1" || t.text == "antiunitary")) name_at = 1;
        if (!old && depth == 0 && logical >= 1 && logical != name_at && t.kind == T::ident && t.text == "old") {
          old = true;
          d.toks.erase(d.toks.begin() + static_cast<std::ptrdiff_t>(k));
          break;
        }
        ++logical;
      }
    }
    Cursor c(d.toks, file_);
    Symmetry s;
    s.at = d.at;
    s.old = old;
    const Token& kind = c.expect_ident("a symmetry kind");
    const std::string& k = kind.text;
    auto letter_ref = [&](const Token& t) {
      if (!letter_ix_.count(t.text)) fail(t.at, "unknown letter '" + t.text + "'");
    };
    auto fresh_name = [&](const Token& t) {
      for (const Symmetry& o : m_.symmetries)
        if (o.name == t.text) fail(t.at, "the symmetry name '" + t.text + "' is used twice");
    };
    if (k == "fermion_parity") {
      fresh_name(kind);
      s.kind = Symmetry::Kind::fermion_parity;
      s.name = k;
      c.expect_end();
    } else if (k == "gradings") {
      c.expect_word("solve");
      c.expect_end();
      fresh_name(kind);
      s.kind = Symmetry::Kind::gradings_solve;
      s.name = k;
    } else if (k == "grading" || k == "u1") {
      const bool grading = k == "grading";
      const Token& n = c.expect_ident("a symmetry name");
      fresh_name(n);
      s.name = n.text;
      s.kind = grading ? Symmetry::Kind::grading : Symmetry::Kind::u1;
      c.expect_word(grading ? "signs" : "charges");
      c.expect(T::equals, "'='");
      c.expect(T::lparen, "'('");
      std::set<std::string> seen;
      while (c.peek().kind != T::rparen) {
        const Token& l = c.expect_ident("a letter name");
        letter_ref(l);
        if (!seen.insert(l.text).second) fail(l.at, "letter '" + l.text + "' is listed twice");
        c.expect(T::colon, "':'");
        if (grading) {
          int sign = 1;
          if (c.accept(T::minus)) sign = -1;
          else c.accept(T::plus);
          const Token& one = c.expect(T::integer, "+1 or -1");
          if (one.text != "1") fail(one.at, "a grading sign is +1 or -1");
          s.signs.emplace_back(l.text, sign);
        } else {
          s.charges.emplace_back(l.text, signed_rational(c));
        }
        if (!c.accept(T::comma)) break;
      }
      c.expect(T::rparen, "')'");
      c.expect_end();
    } else if (k == "antiunitary") {
      const Token& n = c.expect_ident("a symmetry name");
      fresh_name(n);
      s.name = n.text;
      s.kind = Symmetry::Kind::antiunitary;
      s.actions = action_block(c);
      c.expect_end();
    } else if (k == "charge_conjugation") {
      s.name = k;
      s.kind = Symmetry::Kind::charge_conjugation;
      fresh_name(kind);
      s.actions = action_block(c);
      c.expect_end();
    } else {
      fail(kind.at, "unknown symmetry kind '" + k + "' (fermion_parity, grading, gradings, antiunitary, charge_conjugation, u1)");
    }
    m_.symmetries.push_back(std::move(s));
  }

  // --- stage 5 ---
  void check_cycles() {
    enum { fresh, active, done };
    std::map<std::string, int> mark;
    std::function<void(const std::string&)> visit = [&](const std::string& n) {
      mark[n] = active;
      auto it = deps_.find(n);
      if (it != deps_.end()) {
        for (const std::string& o : it->second) {
          if (!deps_.count(o)) continue;
          if (mark[o] == active)
            fail(dep_at_.at(n), "'" + n + "' is defined in terms of itself" + (o == n ? std::string() : std::string(" (through '" + o + "')")));
          if (mark[o] == fresh) visit(o);
        }
      }
      mark[n] = done;
    };
    for (const auto& kv : deps_)
      if (mark[kv.first] == fresh) visit(kv.first);
  }
};

}  // namespace

Model parse_model(std::string_view text, const std::string& file, const std::string& expected_name) {
  Parser p(text, file, expected_name);
  return p.run();
}

Model load_model(const std::string& path, const std::string& expected_name) {
  std::ifstream in(path, std::ios::binary);
  if (!in) throw ModelError(path, Location{0, 0}, "cannot read the model file");
  std::ostringstream ss;
  ss << in.rdbuf();
  const std::string text = ss.str();
  return parse_model(text, path, expected_name);
}

}  // namespace mqm::model
