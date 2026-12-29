// mqm gate --step 2, and mqm run of the plan and characters steps (docs/FILE_FORMATS.md §6, §11.2 to §11.4;
// docs/DESIGN.md §3.3). The runner computes each identity, stores each output and writes each record; the steps
// themselves (steps/plan, steps/characters) are pure functions of their inputs.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdio>
#include <exception>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "exact/sha256.h"
#include "model/check.h"
#include "model/expand.h"
#include "model/parse.h"
#include "runner/engine_info.h"
#include "runner/record.h"
#include "runner/registry.h"
#include "runner/store.h"
#include "steps/characters/characters_step.h"
#include "steps/check/payload.h"
#include "steps/plan/plan_step.h"

namespace mqm::runner {

namespace fs = std::filesystem;

namespace {

using Row = std::array<std::string, 3>;

int complain(const std::string& message, int code) {
  std::fprintf(stderr, "mqm: %s\n", message.c_str());
  return code;
}

std::string read_text_file(const fs::path& path) {
  std::ifstream in(path, std::ios::binary);
  if (!in) throw std::runtime_error("cannot read " + path.string());
  return std::string(std::istreambuf_iterator<char>(in), std::istreambuf_iterator<char>());
}

fs::path store_directory(const CommonOptions& options) { return options.store.empty() ? data_root() / "store" : options.store; }

// The content of the payload section with the given name (docs/FILE_FORMATS.md §11.1), or nullopt.
std::optional<std::string> payload_section(const std::vector<std::byte>& payload, const std::string& wanted) {
  std::size_t pos = 0;
  const auto need = [&](std::size_t n) { return payload.size() - pos >= n; };
  const auto number = [&](int width) {
    std::uint64_t v = 0;
    for (int i = 0; i < width; ++i) v |= static_cast<std::uint64_t>(std::to_integer<unsigned>(payload[pos + static_cast<std::size_t>(i)])) << (8 * i);
    pos += static_cast<std::size_t>(width);
    return v;
  };
  while (pos < payload.size()) {
    if (!need(2)) return std::nullopt;
    const std::size_t name_size = static_cast<std::size_t>(number(2));
    if (!need(name_size)) return std::nullopt;
    const std::string name(reinterpret_cast<const char*>(payload.data() + pos), name_size);
    pos += name_size;
    if (!need(8)) return std::nullopt;
    const std::uint64_t size = number(8);
    if (!need(static_cast<std::size_t>(size))) return std::nullopt;
    if (name == wanted) return std::string(reinterpret_cast<const char*>(payload.data() + pos), static_cast<std::size_t>(size));
    pos += static_cast<std::size_t>(size);
  }
  return std::nullopt;
}

// The three-column rows of the "rows" section, without its header line.
std::optional<std::vector<Row>> rows_of(const std::vector<std::byte>& payload) {
  const std::optional<std::string> text = payload_section(payload, "rows");
  if (!text) return std::nullopt;
  std::vector<Row> rows;
  std::istringstream lines(*text);
  std::string line;
  bool first = true;
  while (std::getline(lines, line)) {
    if (first) {
      first = false;
      continue;
    }
    Row row;
    std::size_t begin = 0;
    for (int column = 0; column < 3; ++column) {
      const std::size_t end = line.find('\t', begin);
      if (column < 2) {
        if (end == std::string::npos) return std::nullopt;
        row[static_cast<std::size_t>(column)] = line.substr(begin, end - begin);
        begin = end + 1;
      } else {
        row[2] = line.substr(begin);
      }
    }
    rows.push_back(std::move(row));
  }
  return rows;
}

bool row_passes(const Row& row) { return row[2] == "verified" || row[2] == "certified" || row[2] == "complete"; }

void append_step_record(const CommonOptions& options, const Header& header, const Stored* stored, double wall,
                        const std::string& status) {
  Record r;
  r.step = header.step;
  r.version = header.version;
  r.parameters = header.parameters;
  r.inputs = header.inputs;
  if (stored != nullptr) {
    r.output = stored->identity;
    r.file_sha256 = stored->file_sha256;
  }
  r.wall_s = wall;
  r.peak_rss_mib = peak_rss_mib();
  r.threads = options.threads;
  r.status = status;
  append_record(data_root(), r);
}

void write_table(const fs::path& out, const std::vector<Row>& rows) {
  if (out.has_parent_path()) fs::create_directories(out.parent_path());
  std::ofstream file(out, std::ios::binary | std::ios::trunc);
  file << "quantity\tkind\tvalue\n";
  for (const Row& row : rows) file << row[0] << "\t" << row[1] << "\t" << row[2] << "\n";
  file.flush();
  if (!file) throw std::runtime_error("cannot write " + out.string());
}

// The identities of the check, plan and characters outputs of one run, from the options alone (docs/DESIGN.md §3.3).
struct Chain {
  fs::path store;
  std::string model_text;
  Header check, plan, characters;
  exact::Digest check_id, plan_id, characters_id;
  mqm::plan::SymmetryMode mode = mqm::plan::SymmetryMode::old;
};

// Throws std::invalid_argument for a bad option, model::ModelError for a model file that does not parse.
Chain make_chain(const CommonOptions& options) {
  if (options.level < 1) throw std::invalid_argument("--level must be at least 1");
  Chain c;
  if (options.symmetries == "old") c.mode = mqm::plan::SymmetryMode::old;
  else if (options.symmetries == "all") c.mode = mqm::plan::SymmetryMode::all;
  else throw std::invalid_argument("--symmetries must be old or all");

  const fs::path model_path = options.model_file.empty() ? fs::path(MQM_MODELS_DIR) / (options.model + ".model")
                                                         : options.model_file;
  c.model_text = read_text_file(model_path);
  const model::Settings settings = model::Settings::parse(options.set);
  c.store = store_directory(options);

  c.check.step = "check";
  c.check.version = chosen_version(options, "check");
  c.check.parameters = steps::check::canonical_settings(settings);
  c.check.inputs.push_back(InputRef{"model", exact::sha256(c.model_text)});
  c.check.engine = engine_digest();
  c.check_id = identity(c.check);

  const model::Model parsed = model::parse_model(c.model_text, options.model + ".model", options.model);
  const std::string state = parsed.states.empty() ? std::string() : parsed.states.front().name;
  c.plan.step = steps::plan::kStep;
  c.plan.version = chosen_version(options, steps::plan::kStep);
  c.plan.parameters = "level=" + std::to_string(options.level) + ";state=" + state + ";symmetries=" + options.symmetries;
  c.plan.inputs.push_back(InputRef{"check", c.check_id});
  c.plan.engine = engine_digest();
  c.plan_id = identity(c.plan);

  c.characters.step = steps::characters::kStep;
  c.characters.version = chosen_version(options, steps::characters::kStep);
  c.characters.parameters.clear();
  c.characters.inputs.push_back(InputRef{"plan", c.plan_id});
  c.characters.engine = engine_digest();
  c.characters_id = identity(c.characters);
  return c;
}

// The stored output of the check step; throws when it is absent, and returns it with whether its rows all pass.
struct CheckOutput {
  std::vector<std::byte> payload;
  bool passed = false;
};

std::optional<CheckOutput> stored_check(const Chain& c) {
  const std::optional<Loaded> loaded = read_output(c.store, "check", c.check_id);
  if (!loaded) return std::nullopt;
  const std::optional<std::vector<Row>> rows = rows_of(loaded->payload);
  CheckOutput out;
  out.payload = loaded->payload;
  out.passed = rows && !rows->empty() && std::all_of(rows->begin(), rows->end(), row_passes);
  return out;
}

// The plan step, from the stored check output. Reuses the stored plan when `recompute` is false and it exists.
std::vector<std::byte> execute_plan(const CommonOptions& options, const Chain& c, const CheckOutput& check, bool recompute) {
  if (!recompute) {
    if (const std::optional<Loaded> existing = read_output(c.store, c.plan.step, c.plan_id)) {
      const Stored stored{c.store / c.plan.step / (c.plan_id.hex() + ".bin"), c.plan_id, existing->file_sha256, true};
      append_step_record(options, c.plan, &stored, 0.0, "reused");
      return existing->payload;
    }
  }
  steps::plan::Input input;
  input.model_name = options.model;
  const std::optional<std::string> model_text = payload_section(check.payload, "model");
  const std::optional<std::string> settings = payload_section(check.payload, "settings");
  if (!model_text || !settings) throw std::runtime_error("the stored check output has no model or settings section");
  input.model_text = *model_text;
  std::string comma_separated = *settings;
  std::replace(comma_separated.begin(), comma_separated.end(), ';', ',');
  input.settings = model::Settings::parse(comma_separated);
  input.options.level = options.level;
  input.options.mode = c.mode;
  input.threads = options.threads;
  // the sign gradings the check step solved and certified, when the model solves them (FILE_FORMATS §11.1)
  if (const std::optional<std::string> gradings = payload_section(check.payload, "gradings"))
    input.gradings = model::parse_gradings_table(*gradings);
  if (const std::optional<std::string> observables = payload_section(check.payload, "observables"))
    input.observables = model::parse_observables_table(*observables);

  const double start = monotonic_seconds();
  steps::plan::Output output;
  try {
    output = steps::plan::run(input);
  } catch (...) {
    append_step_record(options, c.plan, nullptr, monotonic_seconds() - start, "failed");
    throw;
  }
  const double wall = monotonic_seconds() - start;
  const Stored stored = write_output(c.store, c.plan, output.payload);
  append_step_record(options, c.plan, &stored, wall, stored.reused ? "reused" : "ok");
  return output.payload;
}

// The characters step, from the stored plan output. Reuses the stored output when `recompute` is false and it exists.
std::vector<std::byte> execute_characters(const CommonOptions& options, const Chain& c, bool recompute) {
  if (!recompute) {
    if (const std::optional<Loaded> existing = read_output(c.store, c.characters.step, c.characters_id)) {
      const Stored stored{c.store / c.characters.step / (c.characters_id.hex() + ".bin"), c.characters_id,
                          existing->file_sha256, true};
      append_step_record(options, c.characters, &stored, 0.0, "reused");
      return existing->payload;
    }
  }
  const std::optional<Loaded> plan = read_output(c.store, c.plan.step, c.plan_id);
  if (!plan) throw std::runtime_error("the plan step's output is not in the store; run the plan step first");
  steps::characters::Input input;
  input.plan_payload = plan->payload;
  input.threads = options.threads;

  const double start = monotonic_seconds();
  steps::characters::Output output;
  try {
    output = steps::characters::run(input);
  } catch (...) {
    append_step_record(options, c.characters, nullptr, monotonic_seconds() - start, "failed");
    throw;
  }
  const double wall = monotonic_seconds() - start;
  const Stored stored = write_output(c.store, c.characters, output.payload);
  append_step_record(options, c.characters, &stored, wall, stored.reused ? "reused" : "ok");
  return output.payload;
}

// What a failure of either step means for the exit code.
int report(const std::exception& error) {
  if (dynamic_cast<const steps::characters::NotImplemented*>(&error) != nullptr)
    return complain(std::string("not implemented: ") + error.what(), kNotImplemented);
  if (dynamic_cast<const model::ModelError*>(&error) != nullptr)
    return complain(std::string("malformed model: ") + error.what(), kFailure);
  return complain(error.what(), kFailure);
}

}  // namespace

int gate_characters(const GateOptions& options) {
  if (options.out.empty()) return complain("mqm gate needs --out", kFailure);
  std::optional<Chain> made;
  try {
    made = make_chain(options);
  } catch (const model::ModelError& error) {
    return complain(std::string("malformed model: ") + error.what(), kCheckFailed);
  } catch (const std::exception& error) {
    return report(error);
  }
  try {
    const Chain& chain = *made;
    std::optional<CheckOutput> check = stored_check(chain);
    if (!check) {
      const int code = run_check(options);
      if (code != kDone) return code;
      check = stored_check(chain);
    }
    if (!check) return complain("the check step's output is not in the store", kFailure);
    if (!check->passed) return complain("the checks of step 1 fail for this model", kCheckFailed);
    execute_plan(options, chain, *check, false);
    const std::vector<std::byte> payload = execute_characters(options, chain, false);
    const std::optional<std::vector<Row>> rows = rows_of(payload);
    if (!rows) return complain("the characters output has no rows section", kFailure);
    write_table(options.out, *rows);
    return kDone;
  } catch (const std::exception& error) {
    return report(error);
  }
}

int run_plan(const CommonOptions& options) {
  try {
    const Chain chain = make_chain(options);
    const std::optional<CheckOutput> check = stored_check(chain);
    if (!check) return complain("the check step's output is not in the store; run the check step first", kFailure);
    if (!check->passed) return complain("the checks of step 1 fail for this model", kCheckFailed);
    execute_plan(options, chain, *check, true);
    return kDone;
  } catch (const std::exception& error) {
    return report(error);
  }
}

int run_characters(const CommonOptions& options) {
  try {
    const Chain chain = make_chain(options);
    execute_characters(options, chain, true);
    return kDone;
  } catch (const std::exception& error) {
    return report(error);
  }
}

}  // namespace mqm::runner
