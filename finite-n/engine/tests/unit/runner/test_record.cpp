// Run records (docs/FILE_FORMATS.md §4): one JSON line with every key, in order.
#include <cctype>
#include <cstdlib>
#include <fstream>
#include <limits>
#include <string>
#include <utility>
#include <vector>

#include "exact/sha256.h"
#include "runner/engine_info.h"
#include "runner/record.h"
#include "runner/store.h"
#include "testing.h"

using namespace mqm;
namespace fs = std::filesystem;

namespace {

// A small JSON reader, enough to validate a record: objects, strings, numbers, true, false, null, arrays. For the
// top-level object it keeps the keys in file order with the raw text of each value.
struct Reader {
  explicit Reader(const std::string& text) : s(text) {}
  const std::string& s;
  std::size_t i = 0;
  bool ok = true;
  std::vector<std::pair<std::string, std::string>> top;
  int depth = 0;

  void space() {
    while (i < s.size() && (s[i] == ' ' || s[i] == '\t')) ++i;
  }
  bool eat(char c) {
    space();
    if (i < s.size() && s[i] == c) {
      ++i;
      return true;
    }
    return false;
  }
  std::string string() {
    std::string out;
    if (!eat('"')) {
      ok = false;
      return out;
    }
    while (i < s.size() && s[i] != '"') {
      const unsigned char c = static_cast<unsigned char>(s[i]);
      if (c < 0x20) ok = false;
      if (c == '\\') {
        ++i;
        if (i >= s.size()) {
          ok = false;
          return out;
        }
        const char e = s[i];
        if (e == 'u') {
          if (i + 4 >= s.size()) ok = false;
          unsigned code = 0;
          for (int k = 1; k <= 4 && i + static_cast<std::size_t>(k) < s.size(); ++k) {
            const char h = s[i + static_cast<std::size_t>(k)];
            if (!std::isxdigit(static_cast<unsigned char>(h))) ok = false;
            code = code * 16 + static_cast<unsigned>(std::isdigit(static_cast<unsigned char>(h)) ? h - '0' : (std::tolower(h) - 'a' + 10));
          }
          out.push_back(static_cast<char>(code));
          i += 4;
        } else if (e == '"' || e == '\\' || e == '/') {
          out.push_back(e);
        } else if (e == 'n') {
          out.push_back('\n');
        } else if (e == 't') {
          out.push_back('\t');
        } else if (e == 'r') {
          out.push_back('\r');
        } else if (e == 'b' || e == 'f') {
          out.push_back(' ');
        } else {
          ok = false;
        }
        ++i;
      } else {
        out.push_back(s[i++]);
      }
    }
    if (i >= s.size()) ok = false;
    ++i;
    return out;
  }
  void number() {
    const std::size_t start = i;
    if (i < s.size() && s[i] == '-') ++i;
    if (i < s.size() && s[i] == '0') {
      ++i;
    } else if (i < s.size() && s[i] >= '1' && s[i] <= '9') {
      while (i < s.size() && std::isdigit(static_cast<unsigned char>(s[i]))) ++i;
    } else {
      ok = false;
    }
    if (i < s.size() && s[i] == '.') {
      ++i;
      if (i >= s.size() || !std::isdigit(static_cast<unsigned char>(s[i]))) ok = false;
      while (i < s.size() && std::isdigit(static_cast<unsigned char>(s[i]))) ++i;
    }
    if (i < s.size() && (s[i] == 'e' || s[i] == 'E')) {
      ++i;
      if (i < s.size() && (s[i] == '+' || s[i] == '-')) ++i;
      if (i >= s.size() || !std::isdigit(static_cast<unsigned char>(s[i]))) ok = false;
      while (i < s.size() && std::isdigit(static_cast<unsigned char>(s[i]))) ++i;
    }
    if (i == start) ok = false;
  }
  void value() {
    space();
    if (i >= s.size()) {
      ok = false;
      return;
    }
    ++depth;
    if (s[i] == '{') {
      ++i;
      if (!eat('}')) {
        do {
          space();
          const std::string key = string();
          if (!eat(':')) ok = false;
          const std::size_t begin = (space(), i);
          value();
          if (depth == 1) top.emplace_back(key, s.substr(begin, i - begin));
        } while (ok && eat(','));
        if (!eat('}')) ok = false;
      }
    } else if (s[i] == '[') {
      ++i;
      if (!eat(']')) {
        do value();
        while (ok && eat(','));
        if (!eat(']')) ok = false;
      }
    } else if (s[i] == '"') {
      string();
    } else if (s.compare(i, 4, "true") == 0) {
      i += 4;
    } else if (s.compare(i, 5, "false") == 0) {
      i += 5;
    } else if (s.compare(i, 4, "null") == 0) {
      i += 4;
    } else {
      number();
    }
    --depth;
  }
};

bool is_hex(const std::string& t, std::size_t n) {
  if (t.size() != n) return false;
  for (const char c : t)
    if (!((c >= '0' && c <= '9') || (c >= 'a' && c <= 'f'))) return false;
  return true;
}

std::vector<std::string> lines_of(const fs::path& p) {
  std::ifstream in(p);
  std::vector<std::string> lines;
  std::string line;
  while (std::getline(in, line)) lines.push_back(line);
  return lines;
}

// The unquoted content of a raw JSON string value.
std::string unquoted(const std::string& raw) {
  Reader r(raw);
  return r.string();
}

}  // namespace

int main(int argc, char** argv) {
  const fs::path work = testing::fresh_directory(argc, argv);
  setenv("MQM_DATA", work.c_str(), 1);

  runner::Record r;
  r.step = "keys";
  r.version = "certified_pivots";
  r.parameters = "N=2;d=3";
  r.inputs = {{"plan", exact::sha256("plan")}, {"characters", exact::sha256("characters")}};
  r.output = exact::sha256("out");
  r.file_sha256 = exact::sha256("file");
  r.wall_s = 1.5;
  r.peak_rss_mib = 283.25;
  r.threads = 4;
  r.status = "ok";
  runner::append_record(runner::data_root(), r);

  std::vector<fs::path> files;
  for (const auto& e : fs::directory_iterator(work / "records")) files.push_back(e.path());
  CHECK_EQ(files.size(), 1u);
  const fs::path file = files.at(0);
  const std::string name = file.filename().string();
  CHECK_EQ(name.size(), 16u);   // YYYY-MM-DD.jsonl
  CHECK(name.substr(10) == ".jsonl");

  std::vector<std::string> lines = lines_of(file);
  CHECK_EQ(lines.size(), 1u);
  const std::string line = lines.at(0);
  Reader reader(line);
  reader.value();
  CHECK(reader.ok);
  CHECK(reader.i == line.size());

  const std::vector<std::string> keys = {"time", "host", "commit", "engine", "step", "version", "parameters", "inputs",
                                         "output", "file_sha256", "wall_s", "peak_rss_mib", "threads", "load1", "status"};
  CHECK_EQ(reader.top.size(), keys.size());
  for (std::size_t k = 0; k < keys.size() && k < reader.top.size(); ++k) CHECK_EQ(reader.top[k].first, keys[k]);
  if (reader.top.size() == keys.size()) {
    const auto& t = reader.top;
    const std::string time = unquoted(t[0].second);
    CHECK_EQ(time.size(), 20u);
    CHECK(time[4] == '-' && time[7] == '-' && time[10] == 'T' && time[13] == ':' && time[16] == ':' && time[19] == 'Z');
    CHECK_EQ(time.substr(0, 10) + ".jsonl", name);   // the file is named by the UTC date of the record
    CHECK(!unquoted(t[1].second).empty());
    CHECK(is_hex(unquoted(t[2].second), 40));
    CHECK_EQ(unquoted(t[2].second), runner::build_commit());
    CHECK_EQ(unquoted(t[3].second), runner::engine_digest().hex());
    CHECK_EQ(unquoted(t[4].second), std::string("keys"));
    CHECK_EQ(unquoted(t[5].second), std::string("certified_pivots"));
    CHECK_EQ(unquoted(t[6].second), std::string("N=2;d=3"));
    {
      Reader in(t[7].second);
      in.value();
      CHECK(in.ok);
      CHECK_EQ(in.top.size(), 2u);
      if (in.top.size() == 2) {
        CHECK_EQ(in.top[0].first, std::string("plan"));
        CHECK_EQ(unquoted(in.top[0].second), exact::sha256("plan").hex());
        CHECK_EQ(in.top[1].first, std::string("characters"));
        CHECK_EQ(unquoted(in.top[1].second), exact::sha256("characters").hex());
      }
    }
    CHECK_EQ(unquoted(t[8].second), exact::sha256("out").hex());
    CHECK_EQ(unquoted(t[9].second), exact::sha256("file").hex());
    CHECK_EQ(std::stod(t[10].second), 1.5);
    CHECK_EQ(std::stod(t[11].second), 283.25);
    CHECK_EQ(t[12].second, std::string("4"));
    CHECK(std::stod(t[13].second) >= 0);
    CHECK_EQ(unquoted(t[14].second), std::string("ok"));
  }

  // A second record is a second line of the same file; hard characters and an empty input list stay valid JSON.
  runner::Record hard = r;
  hard.parameters = "quote\" backslash\\ tab\t newline\n control\x01 end";
  hard.inputs.clear();
  hard.wall_s = 1.0 / 3.0;
  hard.peak_rss_mib = std::numeric_limits<double>::infinity();   // infinity becomes 0, never an invalid number
  hard.status = "capped";
  runner::append_record(runner::data_root(), hard);
  lines = lines_of(file);
  CHECK_EQ(lines.size(), 2u);
  if (lines.size() == 2) {
    Reader second(lines[1]);
    second.value();
    CHECK(second.ok);
    CHECK(second.i == lines[1].size());
    CHECK_EQ(second.top.size(), keys.size());
    if (second.top.size() == keys.size()) {
      CHECK_EQ(unquoted(second.top[6].second), std::string("quote\" backslash\\ tab\t newline\n control\x01 end"));
      CHECK_EQ(second.top[7].second, std::string("{}"));
      CHECK_EQ(std::stod(second.top[10].second), 1.0 / 3.0);   // 17 significant digits read back exactly
      CHECK_EQ(std::stod(second.top[11].second), 0.0);
      CHECK_EQ(unquoted(second.top[14].second), std::string("capped"));
    }
  }

  // The measuring functions.
  const double t0 = runner::monotonic_seconds();
  const double t1 = runner::monotonic_seconds();
  CHECK(t1 >= t0);
  CHECK(runner::peak_rss_mib() > 1.0);
  CHECK(runner::peak_rss_mib() < 5000.0);
  CHECK(runner::load_average_1m() >= 0.0);
  return testing::finish("runner_record");
}
