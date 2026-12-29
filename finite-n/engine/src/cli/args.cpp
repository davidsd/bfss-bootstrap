// The command line of mqm (docs/FILE_FORMATS.md §6, §11.0).
#include "cli/args.h"

#include <charconv>
#include <functional>
#include <map>
#include <set>
#include <stdexcept>
#include <string_view>
#include <utility>

#include "runner/step_names.h"

namespace mqm::cli {

namespace {

using Handler = std::function<void(const std::string&)>;

[[noreturn]] void bad(const std::string& message) { throw std::invalid_argument(message); }

std::vector<std::string> split_list(const std::string& text, const std::string& option) {
  std::vector<std::string> items;
  std::size_t begin = 0;
  while (true) {
    const std::size_t end = text.find(',', begin);
    const std::string item = text.substr(begin, end == std::string::npos ? std::string::npos : end - begin);
    if (item.empty()) bad(option + " has an empty item in '" + text + "'");
    items.push_back(item);
    if (end == std::string::npos) break;
    begin = end + 1;
  }
  return items;
}

int whole_number(const std::string& text, const std::string& option, int minimum) {
  int value = 0;
  const char* first = text.data();
  const char* last = first + text.size();
  const auto [end, status] = std::from_chars(first, last, value);
  if (text.empty() || status != std::errc() || end != last) bad(option + " needs a whole number, not '" + text + "'");
  if (value < minimum) bad(option + " must be at least " + std::to_string(minimum));
  return value;
}

bool name_character(char c) {
  return (c >= 'a' && c <= 'z') || (c >= 'A' && c <= 'Z') || (c >= '0' && c <= '9') || c == '_' || c == '-';
}

// A model name or a version name: letters, digits, '_' and '-', so a name can never be a path.
void check_name(const std::string& text, const std::string& what) {
  if (text.empty()) bad(what + " is empty");
  for (const char c : text)
    if (!name_character(c)) bad(what + " '" + text + "' may contain only letters, digits, '_' and '-'");
}

void check_engine_step(const std::string& name, const std::string& option) {
  if (runner::engine_step_index(name) == runner::kEngineSteps.size())
    bad(option + " names '" + name + "', which is no engine step");
}

// The options both commands share, bound to a CommonOptions.
void add_common(std::map<std::string, Handler>& table, runner::CommonOptions& o) {
  table["--model"] = [&o](const std::string& v) {
    check_name(v, "--model");
    o.model = v;
  };
  table["--model-file"] = [&o](const std::string& v) {
    if (v.empty()) bad("--model-file is empty");
    o.model_file = v;
  };
  table["--set"] = [&o](const std::string& v) { o.set = v; };
  table["--level"] = [&o](const std::string& v) { o.level = whole_number(v, "--level", 0); };
  table["--threads"] = [&o](const std::string& v) { o.threads = whole_number(v, "--threads", 1); };
  table["--symmetries"] = [&o](const std::string& v) {
    if (v != "old" && v != "all") bad("--symmetries must be old or all, not '" + v + "'");
    o.symmetries = v;
  };
  table["--store"] = [&o](const std::string& v) {
    if (v.empty()) bad("--store is empty");
    o.store = v;
  };
}

}  // namespace

std::string usage() {
  std::string text = "usage:\n";
  text += "  mqm gate --step S --model NAME --out FILE [--level L] [--threads T] [--symmetries old|all] [--store DIR]\n";
  text += "           [--certificates DIR] [--points FILE] [--version STEP=NAME,...] [--set key=value,...]\n";
  text += "           [--model-file PATH]\n";
  text += "  mqm run  (--steps NAME[,NAME...] | --through NAME) --model NAME [--level L] [--threads T]\n";
  text += "           [--symmetries old|all] [--store DIR] [--version STEP=NAME,...] [--set key=value,...]\n";
  text += "           [--model-file PATH]\n";
  text += "  mqm versions\n";
  text += "  mqm help\n";
  return text;
}

std::optional<Parsed> parse_arguments(const std::vector<std::string>& arguments, std::string& error) {
  Parsed parsed;
  try {
    if (arguments.empty()) bad("no command");
    const std::string& command = arguments[0];
    if (command == "help" || command == "--help" || command == "-h") {
      if (arguments.size() > 1) bad("help takes no arguments");
      parsed.command = Command::help;
      return parsed;
    }
    if (command == "versions") {
      if (arguments.size() > 1) bad("versions takes no arguments");
      parsed.command = Command::versions;
      return parsed;
    }

    std::map<std::string, Handler> options;
    std::set<std::string> required;
    std::set<std::string> repeatable = {"--version"};
    runner::CommonOptions* common = nullptr;
    if (command == "gate") {
      parsed.command = Command::gate;
      runner::GateOptions& g = parsed.gate;
      common = &g;
      add_common(options, g);
      options["--step"] = [&g](const std::string& v) {
        g.step = whole_number(v, "--step", 1);
        if (g.step > 8) bad("--step must be from 1 to 8");
      };
      options["--certificates"] = [&g](const std::string& v) {
        if (v.empty()) bad("--certificates is empty");
        g.certificates = v;
      };
      options["--out"] = [&g](const std::string& v) {
        if (v.empty()) bad("--out is empty");
        g.out = v;
      };
      options["--points"] = [&g](const std::string& v) {
        if (v.empty()) bad("--points is empty");
        g.points = v;
      };
      required = {"--step", "--model", "--out"};
    } else if (command == "run") {
      parsed.command = Command::run;
      runner::RunOptions& r = parsed.run;
      common = &r;
      add_common(options, r);
      options["--steps"] = [&r](const std::string& v) {
        r.steps = split_list(v, "--steps");
        for (const std::string& name : r.steps) check_engine_step(name, "--steps");
      };
      options["--through"] = [&r](const std::string& v) {
        check_engine_step(v, "--through");
        r.through = v;
      };
      required = {"--model"};
    } else {
      bad("unknown command '" + command + "'");
    }
    runner::CommonOptions& c = *common;
    options["--version"] = [&c](const std::string& v) {
      for (const std::string& item : split_list(v, "--version")) {
        const std::size_t equals = item.find('=');
        if (equals == std::string::npos) bad("--version needs STEP=NAME, not '" + item + "'");
        const std::string step = item.substr(0, equals);
        const std::string name = item.substr(equals + 1);
        check_engine_step(step, "--version");
        check_name(name, "the version name in --version");
        c.versions.emplace_back(step, name);
      }
    };

    std::set<std::string> seen;
    for (std::size_t i = 1; i < arguments.size(); ++i) {
      const std::string& argument = arguments[i];
      if (argument.rfind("--", 0) != 0) bad("unexpected argument '" + argument + "'");
      std::string name = argument;
      std::string value;
      bool has_value = false;
      if (const std::size_t equals = argument.find('='); equals != std::string::npos) {
        name = argument.substr(0, equals);
        value = argument.substr(equals + 1);
        has_value = true;
      }
      const auto handler = options.find(name);
      if (handler == options.end()) bad("unknown option " + name);
      if (!has_value) {
        if (i + 1 >= arguments.size()) bad(name + " needs a value");
        value = arguments[++i];
      }
      if (!seen.insert(name).second && repeatable.count(name) == 0) bad(name + " is given twice");
      handler->second(value);
    }
    for (const std::string& name : required)
      if (seen.count(name) == 0) bad(command + " needs " + name);
    if (parsed.command == Command::run) {
      const bool steps = seen.count("--steps") != 0;
      const bool through = seen.count("--through") != 0;
      if (steps == through) bad("run needs exactly one of --steps and --through");
    }
    return parsed;
  } catch (const std::invalid_argument& problem) {
    error = problem.what();
    return std::nullopt;
  }
}

}  // namespace mqm::cli
