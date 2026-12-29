#pragma once
// Writing JSON text for the records (docs/FILE_FORMATS.md §4). Private to the runner.
#include <cstdio>
#include <cmath>
#include <string>
#include <string_view>

namespace mqm::runner::json {

inline constexpr char kQuote = 0x22;
inline constexpr char kBackslash = 0x5c;

// A JSON string literal, escaped. Bytes below 0x20 become \u00XX; other bytes pass through (UTF-8 stays UTF-8).
inline std::string quote(std::string_view s) {
  std::string out;
  out.push_back(kQuote);
  for (const char c : s) {
    const unsigned char u = static_cast<unsigned char>(c);
    if (c == kQuote || c == kBackslash) {
      out.push_back(kBackslash);
      out.push_back(c);
    } else if (u == '\n') {
      out.push_back(kBackslash);
      out.push_back('n');
    } else if (u == '\t') {
      out.push_back(kBackslash);
      out.push_back('t');
    } else if (u == '\r') {
      out.push_back(kBackslash);
      out.push_back('r');
    } else if (u < 0x20) {
      char buffer[8];
      std::snprintf(buffer, sizeof buffer, "u%04x", static_cast<unsigned>(u));
      out.push_back(kBackslash);
      out += buffer;
    } else {
      out.push_back(c);
    }
  }
  out.push_back(kQuote);
  return out;
}

// A number with 17 significant digits (docs/FILE_FORMATS.md §1); JSON has no infinity or NaN, so those become 0.
inline std::string number(double v) {
  if (!std::isfinite(v)) v = 0;
  char buffer[40];
  std::snprintf(buffer, sizeof buffer, "%.17g", v);
  return buffer;
}

}  // namespace mqm::runner::json
