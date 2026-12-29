#pragma once
// Run records (docs/FILE_FORMATS.md §4). The program's own bookkeeping; the gate never takes times from them.
#include <filesystem>
#include <string>
#include <vector>

#include "exact/sha256.h"
#include "runner/store.h"

namespace mqm::runner {

struct Record {
  std::string step, version, parameters;
  std::vector<InputRef> inputs;
  exact::Digest output, file_sha256;
  double wall_s = 0;
  double peak_rss_mib = 0;
  int threads = 1;
  std::string status;   // ok, reused, failed, capped
};

// Appends one JSON object, on one line, to <data_root>/records/<YYYY-MM-DD>.jsonl (UTC date), with the keys of
// docs/FILE_FORMATS.md §4 in that order; time, host, commit, engine and load1 are filled in here.
void append_record(const std::filesystem::path& data_root, const Record& r);

// The process's own wall clock, peak resident memory (getrusage) and the 1-minute load average, for records only.
double monotonic_seconds();
double peak_rss_mib();
double load_average_1m();

}  // namespace mqm::runner
