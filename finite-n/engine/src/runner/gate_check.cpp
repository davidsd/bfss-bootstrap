// mqm gate --step 1, and mqm run of the check step (docs/FILE_FORMATS.md §6, §11.0, §11.1; docs/DESIGN.md §3.3).
//
// The runner computes the identity, stores the output and writes the record; the step itself (steps/check) is a pure
// function of its input.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdio>
#include <cstring>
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
#include "model/expand.h"
#include "model/parse.h"
#include "runner/engine_info.h"
#include "runner/record.h"
#include "runner/registry.h"
#include "runner/store.h"
#include "steps/check/check_step.h"
#include "steps/check/payload.h"

namespace mqm::runner {

namespace fs = std::filesystem;

namespace {

using Row = std::array<std::string, 3>;

struct Outcome {
  std::vector<Row> rows;
  bool passed = false;
};

int complain(const std::string& message, int code) {
  std::fprintf(stderr, "mqm: %s\n", message.c_str());
  return code;
}

std::string read_text_file(const fs::path& path) {
  std::ifstream in(path, std::ios::binary);
  if (!in) throw std::runtime_error("cannot read " + path.string());
  return std::string(std::istreambuf_iterator<char>(in), std::istreambuf_iterator<char>());
}


fs::path store_directory(const CommonOptions& options) {
  return options.store.empty() ? data_root() / "store" : options.store;
}

// The content of the payload section with the given name (docs/FILE_FORMATS.md §11.1), or nullopt.
std::optional<std::string> payload_section(const std::vector<std::byte>& payload, const std::string& wanted) {
  std::size_t pos = 0;
  const auto need = [&](std::size_t n) { return payload.size() - pos >= n; };
  const auto number = [&](int width) {
    std::uint64_t v = 0;
    for (int i = 0; i < width; ++i) v |= static_cast<std::uint64_t>(std::to_integer<unsigned>(payload[pos + i])) << (8 * i);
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

// Every row of a passing check has one of these values (src/model/check.h).
bool row_passes(const Row& row) { return row[2] == "verified" || row[2] == "certified" || row[2] == "complete"; }

void append_check_record(const CommonOptions& options, const Header& header, const Stored* stored, double wall,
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

// Runs the check step into the store, or reuses its stored output when `recompute` is false and the identity exists.
// Throws on anything but a malformed model file; a malformed file is reported and gives nullopt.
std::optional<Outcome> execute_check(const CommonOptions& options, bool recompute) {
  const fs::path model_path = options.model_file.empty() ? fs::path(MQM_MODELS_DIR) / (options.model + ".model")
                                                         : options.model_file;
  const std::string model_text = read_text_file(model_path);
  const model::Settings settings = model::Settings::parse(options.set);

  Header header;
  header.step = steps::check::kStep;
  header.version = chosen_version(options, steps::check::kStep);
  header.parameters = steps::check::canonical_settings(settings);
  header.inputs.push_back(InputRef{"model", exact::sha256(model_text)});
  header.engine = engine_digest();
  const fs::path store = store_directory(options);

  if (!recompute) {
    if (const std::optional<Loaded> existing = read_output(store, header.step, identity(header))) {
      if (const std::optional<std::vector<Row>> rows = rows_of(existing->payload)) {
        Outcome outcome;
        outcome.rows = *rows;
        outcome.passed = !rows->empty() && std::all_of(rows->begin(), rows->end(), row_passes);
        Stored stored{store / header.step / (identity(header).hex() + ".bin"), identity(header), existing->file_sha256, true};
        append_check_record(options, header, &stored, 0.0, "reused");
        return outcome;
      }
    }
  }

  steps::check::Input input;
  input.model_name = options.model;
  input.model_text = model_text;
  input.settings = settings;
  input.threads = options.threads;

  const double start = monotonic_seconds();
  steps::check::Output output;
  try {
    output = steps::check::run(input);
  } catch (const model::ModelError& error) {
    append_check_record(options, header, nullptr, monotonic_seconds() - start, "failed");
    std::fprintf(stderr, "mqm: malformed model: %s\n", error.what());
    return std::nullopt;
  }
  const double wall = monotonic_seconds() - start;

  const Stored stored = write_output(store, header, output.payload);
  append_check_record(options, header, &stored, wall, stored.reused ? "reused" : "ok");

  Outcome outcome;
  outcome.rows = output.report.gate_rows();
  outcome.passed = output.report.passed();
  if (!outcome.passed) std::fprintf(stderr, "%s", output.report.text().c_str());
  return outcome;
}

void write_table(const fs::path& out, const std::vector<Row>& rows) {
  if (out.has_parent_path()) fs::create_directories(out.parent_path());
  std::ofstream file(out, std::ios::binary | std::ios::trunc);
  file << "quantity\tkind\tvalue\n";
  for (const Row& row : rows) file << row[0] << "\t" << row[1] << "\t" << row[2] << "\n";
  file.flush();
  if (!file) throw std::runtime_error("cannot write " + out.string());
}

}  // namespace

int gate_check(const GateOptions& options) {
  if (options.out.empty()) return complain("mqm gate needs --out", kFailure);
  try {
    const std::optional<Outcome> outcome = execute_check(options, false);
    if (!outcome) return kCheckFailed;
    write_table(options.out, outcome->rows);
    return outcome->passed ? kDone : kCheckFailed;
  } catch (const std::exception& error) {
    return complain(error.what(), kFailure);
  }
}

int run_check(const CommonOptions& options) {
  try {
    const std::optional<Outcome> outcome = execute_check(options, true);
    if (!outcome) return kCheckFailed;
    return outcome->passed ? kDone : kCheckFailed;
  } catch (const std::exception& error) {
    return complain(error.what(), kFailure);
  }
}

}  // namespace mqm::runner
