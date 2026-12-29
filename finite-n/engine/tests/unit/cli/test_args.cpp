// The command line (docs/FILE_FORMATS.md §6, §11.0): every option, and what is rejected.
#include <string>
#include <vector>

#include "cli/args.h"
#include "testing.h"

using namespace mqm;

namespace {

using Args = std::vector<std::string>;

std::optional<cli::Parsed> parse(const Args& a, std::string* why = nullptr) {
  std::string error;
  auto result = cli::parse_arguments(a, error);
  if (why != nullptr) *why = error;
  if (result) CHECK(error.empty());
  return result;
}

bool rejected(const Args& a) {
  std::string error;
  const bool refused = !cli::parse_arguments(a, error).has_value();
  if (refused && error.empty()) {
    testing::report(__FILE__, __LINE__, "a refusal without a message");
  }
  return refused;
}

}  // namespace

int main() {
  // mqm gate with every option of docs/FILE_FORMATS.md §6 and §11.0.
  {
    const auto p = parse({"gate", "--step", "1", "--model", "alpha", "--level", "9", "--threads", "4", "--symmetries", "all",
                          "--store", "/s", "--certificates", "/c", "--out", "/o.tsv", "--points", "/p.tsv", "--version",
                          "check=one,gram=split", "--version", "solve=mosek", "--set", "N=2,d=3", "--model-file", "/m.model"});
    CHECK(p.has_value());
    if (p) {
      CHECK(p->command == cli::Command::gate);
      CHECK_EQ(p->gate.step, 1);
      CHECK_EQ(p->gate.model, std::string("alpha"));
      CHECK_EQ(p->gate.level, 9);
      CHECK_EQ(p->gate.threads, 4);
      CHECK_EQ(p->gate.symmetries, std::string("all"));
      CHECK(p->gate.store == "/s");
      CHECK(p->gate.certificates == "/c");
      CHECK(p->gate.out == "/o.tsv");
      CHECK(p->gate.points == "/p.tsv");
      CHECK_EQ(p->gate.set, std::string("N=2,d=3"));
      CHECK(p->gate.model_file == "/m.model");
      const std::vector<std::pair<std::string, std::string>> versions = {{"check", "one"}, {"gram", "split"}, {"solve", "mosek"}};
      CHECK(p->gate.versions == versions);
    }
  }
  // Defaults, and the equals form.
  {
    const auto p = parse({"gate", "--step=3", "--model=beta", "--out=/o"});
    CHECK(p.has_value());
    if (p) {
      CHECK_EQ(p->gate.step, 3);
      CHECK_EQ(p->gate.level, 0);
      CHECK_EQ(p->gate.threads, 1);
      CHECK_EQ(p->gate.symmetries, std::string("old"));
      CHECK(p->gate.store.empty() && p->gate.certificates.empty() && p->gate.points.empty() && p->gate.model_file.empty());
      CHECK(p->gate.set.empty() && p->gate.versions.empty());
    }
  }
  // Every step 1 to 8.
  for (int s = 1; s <= 8; ++s) {
    const auto p = parse({"gate", "--step", std::to_string(s), "--model", "m", "--out", "o"});
    CHECK(p.has_value() && p->gate.step == s);
  }
  // mqm run with --steps, and with --through.
  {
    const auto p = parse({"run", "--steps", "rows,specialize,elimination", "--model", "alpha", "--level", "10", "--threads", "2",
                          "--symmetries", "all", "--store", "/s", "--version", "rows=one", "--set", "N=3", "--model-file", "/m"});
    CHECK(p.has_value());
    if (p) {
      CHECK(p->command == cli::Command::run);
      const std::vector<std::string> steps = {"rows", "specialize", "elimination"};
      CHECK(p->run.steps == steps);
      CHECK(p->run.through.empty());
      CHECK_EQ(p->run.model, std::string("alpha"));
      CHECK_EQ(p->run.level, 10);
      CHECK_EQ(p->run.threads, 2);
      CHECK_EQ(p->run.symmetries, std::string("all"));
      CHECK(p->run.store == "/s");
      CHECK_EQ(p->run.set, std::string("N=3"));
      CHECK(p->run.model_file == "/m");
      CHECK_EQ(p->run.versions.size(), 1u);
    }
  }
  {
    const auto p = parse({"run", "--through", "reduce", "--model", "alpha", "--level", "9", "--threads", "1", "--store", "/s"});
    CHECK(p.has_value());
    if (p) {
      CHECK_EQ(p->run.through, std::string("reduce"));
      CHECK(p->run.steps.empty());
      CHECK_EQ(p->run.symmetries, std::string("old"));
    }
  }
  {
    const auto p = parse({"run", "--steps", "check", "--model", "m"});
    CHECK(p.has_value() && p->run.steps.size() == 1);
  }
  // Every engine step name is accepted by --steps, --through and --version.
  for (const std::string name : {"check", "plan", "characters", "keys", "rows", "specialize", "elimination", "operator_set", "units",
                                 "quotient", "gram", "prepare", "reduce", "solve", "certify"}) {
    CHECK(parse({"run", "--steps", name, "--model", "m"}).has_value());
    CHECK(parse({"run", "--through", name, "--model", "m"}).has_value());
    CHECK(parse({"run", "--steps", "keys", "--model", "m", "--version", name + "=v"}).has_value());
  }
  // versions and help.
  {
    const auto p = parse({"versions"});
    CHECK(p.has_value() && p->command == cli::Command::versions);
    CHECK(parse({"help"}).has_value());
    CHECK(parse({"--help"}).has_value());
    CHECK(parse({"-h"}).has_value());
  }

  // Rejected: no command, unknown commands, unknown options, extra arguments.
  CHECK(rejected({}));
  CHECK(rejected({"frobnicate"}));
  CHECK(rejected({"gate"}));
  CHECK(rejected({"run"}));
  CHECK(rejected({"versions", "--all"}));
  CHECK(rejected({"versions", "extra"}));
  CHECK(rejected({"help", "me"}));
  const Args gate = {"gate", "--step", "1", "--model", "m", "--out", "o"};
  const auto with = [&](Args extra) {
    Args a = gate;
    a.insert(a.end(), extra.begin(), extra.end());
    return a;
  };
  CHECK(!rejected(gate));
  CHECK(rejected(with({"--bogus", "1"})));
  CHECK(rejected(with({"--bogus"})));
  CHECK(rejected(with({"--stepp", "1"})));
  CHECK(rejected(with({"--Level", "1"})));
  CHECK(rejected(with({"-l", "1"})));
  CHECK(rejected(with({"--steps", "check"})));      // an option of run
  CHECK(rejected(with({"--through", "check"})));
  CHECK(rejected(with({"stray"})));
  CHECK(rejected(with({"--level"})));                // a missing value
  CHECK(rejected(with({"--level", "1", "--level", "2"})));   // given twice
  CHECK(rejected(with({"--level=1", "--level", "2"})));
  CHECK(rejected(with({"--model", "n"})));
  CHECK(rejected(with({"--out", "p"})));
  CHECK(rejected(with({"--set", "N=2", "--set", "N=3"})));
  // Required options.
  CHECK(rejected({"gate", "--model", "m", "--out", "o"}));
  CHECK(rejected({"gate", "--step", "1", "--out", "o"}));
  CHECK(rejected({"gate", "--step", "1", "--model", "m"}));
  CHECK(rejected({"run", "--steps", "check"}));
  CHECK(rejected({"run", "--model", "m"}));
  CHECK(rejected({"run", "--model", "m", "--steps", "check", "--through", "check"}));
  CHECK(rejected({"run", "--model", "m", "--through", "check", "--steps", "check"}));
  CHECK(rejected({"run", "--steps", "check", "--model", "m", "--step", "1"}));
  CHECK(rejected({"run", "--steps", "check", "--model", "m", "--out", "o"}));
  CHECK(rejected({"run", "--steps", "check", "--model", "m", "--certificates", "c"}));
  CHECK(rejected({"run", "--steps", "check", "--model", "m", "--points", "p"}));
  // Bad values.
  for (const std::string bad : {"0", "9", "10", "-1", "1x", "x", "", "1.5", " 1", "99999999999999999999"})
    CHECK(rejected({"gate", "--step", bad, "--model", "m", "--out", "o"}));
  for (const std::string bad : {"0", "-2", "x", "", "1.5", "2 "}) CHECK(rejected(with({"--threads", bad})));
  for (const std::string bad : {"-1", "x", "", "1e3", "0x10"}) CHECK(rejected(with({"--level", bad})));
  CHECK(!rejected(with({"--level", "0"})));
  for (const std::string bad : {"", "new", "OLD", "reference", "both"}) CHECK(rejected(with({"--symmetries", bad})));
  CHECK(!rejected(with({"--symmetries", "old"})));
  CHECK(!rejected(with({"--symmetries", "all"})));
  CHECK(rejected(with({"--version", "check"})));
  CHECK(rejected(with({"--version", "check="})));
  CHECK(rejected(with({"--version", "=one"})));
  CHECK(rejected(with({"--version", "nosuch=one"})));
  CHECK(rejected(with({"--version", "check=one,"})));
  CHECK(rejected(with({"--version", "check=a/b"})));
  CHECK(rejected(with({"--version", ""})));
  for (const std::string bad : {"", "a/b", "../x", "a b", "a.model", "a,b"}) CHECK(rejected({"gate", "--step", "1", "--model", bad, "--out", "o"}));
  CHECK(rejected(with({"--out", ""})));
  CHECK(rejected(with({"--store", ""})));
  CHECK(rejected({"run", "--steps", "", "--model", "m"}));
  CHECK(rejected({"run", "--steps", "check,", "--model", "m"}));
  CHECK(rejected({"run", "--steps", "check,,keys", "--model", "m"}));
  CHECK(rejected({"run", "--steps", "nosuch", "--model", "m"}));
  CHECK(rejected({"run", "--steps", "check,nosuch", "--model", "m"}));
  CHECK(rejected({"run", "--through", "nosuch", "--model", "m"}));
  CHECK(rejected({"run", "--through", "check,keys", "--model", "m"}));

  // An error message names the problem.
  {
    std::string why;
    CHECK(!parse({"gate", "--step", "1", "--model", "m", "--out", "o", "--bogus", "1"}, &why).has_value());
    CHECK(why.find("--bogus") != std::string::npos);
    CHECK(!parse({"gate", "--step", "11", "--model", "m", "--out", "o"}, &why).has_value());
    CHECK(why.find("--step") != std::string::npos);
  }
  CHECK(!cli::usage().empty());
  CHECK(cli::usage().find("mqm versions") != std::string::npos);
  CHECK_EQ(cli::kUsageError, 2);
  return testing::finish("cli_args");
}
