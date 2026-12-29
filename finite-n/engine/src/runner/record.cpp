// Run records (docs/FILE_FORMATS.md §4).
#include "runner/record.h"

#include <fcntl.h>
#include <sys/resource.h>
#include <unistd.h>

#include <cerrno>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <ctime>
#include <stdexcept>
#include <system_error>

#include "runner/engine_info.h"
#include "runner/json.h"

namespace mqm::runner {

namespace {

std::string hostname() {
  char buffer[256];
  if (::gethostname(buffer, sizeof buffer) != 0) return "unknown";
  buffer[sizeof buffer - 1] = '\0';
  return buffer;
}

// The current UTC time as "YYYY-MM-DDTHH:MM:SSZ".
std::string utc_timestamp() {
  const std::time_t now = std::time(nullptr);
  std::tm utc{};
  gmtime_r(&now, &utc);
  char buffer[32];
  std::strftime(buffer, sizeof buffer, "%Y-%m-%dT%H:%M:%SZ", &utc);
  return buffer;
}

std::string pair(const std::string& key, const std::string& value_text) { return json::quote(key) + ": " + value_text; }

}  // namespace

void append_record(const std::filesystem::path& data_root_dir, const Record& r) {
  const std::string time = utc_timestamp();
  std::string inputs = "{";
  for (std::size_t i = 0; i < r.inputs.size(); ++i) {
    if (i > 0) inputs += ", ";
    inputs += pair(r.inputs[i].name, json::quote(r.inputs[i].digest.hex()));
  }
  inputs += "}";

  std::string line = "{";
  line += pair("time", json::quote(time)) + ", ";
  line += pair("host", json::quote(hostname())) + ", ";
  line += pair("commit", json::quote(build_commit())) + ", ";
  line += pair("engine", json::quote(engine_digest().hex())) + ", ";
  line += pair("step", json::quote(r.step)) + ", ";
  line += pair("version", json::quote(r.version)) + ", ";
  line += pair("parameters", json::quote(r.parameters)) + ", ";
  line += pair("inputs", inputs) + ", ";
  line += pair("output", json::quote(r.output.hex())) + ", ";
  line += pair("file_sha256", json::quote(r.file_sha256.hex())) + ", ";
  line += pair("wall_s", json::number(r.wall_s)) + ", ";
  line += pair("peak_rss_mib", json::number(r.peak_rss_mib)) + ", ";
  line += pair("threads", std::to_string(r.threads)) + ", ";
  line += pair("load1", json::number(load_average_1m())) + ", ";
  line += pair("status", json::quote(r.status));
  line += "}\n";

  const std::filesystem::path dir = data_root_dir / "records";
  std::filesystem::create_directories(dir);
  const std::filesystem::path file = dir / (time.substr(0, 10) + ".jsonl");
  const int fd = ::open(file.c_str(), O_WRONLY | O_CREAT | O_APPEND, 0644);
  if (fd < 0) throw std::runtime_error("cannot open " + file.string() + ": " + std::strerror(errno));
  // One write call, so that concurrent runs append whole lines.
  const char* p = line.data();
  std::size_t left = line.size();
  while (left > 0) {
    const ssize_t n = ::write(fd, p, left);
    if (n < 0) {
      if (errno == EINTR) continue;
      const int saved = errno;
      ::close(fd);
      throw std::runtime_error("cannot write " + file.string() + ": " + std::strerror(saved));
    }
    p += n;
    left -= static_cast<std::size_t>(n);
  }
  if (::close(fd) != 0) throw std::runtime_error("cannot close " + file.string());
}

double monotonic_seconds() {
  using clock = std::chrono::steady_clock;
  return std::chrono::duration<double>(clock::now().time_since_epoch()).count();
}

double peak_rss_mib() {
  rusage usage{};
  if (::getrusage(RUSAGE_SELF, &usage) != 0) return 0;
  // ru_maxrss is in bytes on macOS.
  return static_cast<double>(usage.ru_maxrss) / 1048576.0;
}

double load_average_1m() {
  double load[1] = {0};
  if (::getloadavg(load, 1) < 1) return 0;
  return load[0];
}

}  // namespace mqm::runner
