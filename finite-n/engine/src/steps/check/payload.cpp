// The check step's payload encoding (docs/FILE_FORMATS.md §11.1).
#include "steps/check/payload.h"

#include "plan/payload.h"

#include <algorithm>
#include <cstdint>
#include <stdexcept>
#include <utility>

namespace mqm::steps::check {

namespace {

using mqm::plan::put_section;

}  // namespace

std::string canonical_settings(const model::Settings& settings) {
  std::vector<std::pair<std::string, std::string>> pairs;
  for (const auto& [key, value] : settings.values) pairs.emplace_back(key, value.str());
  std::stable_sort(pairs.begin(), pairs.end(), [](const auto& a, const auto& b) { return a.first < b.first; });
  std::string text;
  for (std::size_t i = 0; i < pairs.size(); ++i) {
    if (i > 0) text += ";";
    text += pairs[i].first + "=" + pairs[i].second;
  }
  return text;
}

std::string rows_table(const std::vector<std::array<std::string, 3>>& rows) {
  std::string text = "quantity\tkind\tvalue\n";
  for (const auto& row : rows) text += row[0] + "\t" + row[1] + "\t" + row[2] + "\n";
  return text;
}

std::vector<std::byte> encode_payload(const std::string& model_text, const std::string& settings,
                                      const std::string& rows, const std::string& report, const std::string* gradings,
                                      const std::string* observables) {
  std::vector<std::byte> out;
  out.reserve(model_text.size() + settings.size() + rows.size() + report.size() + 64);
  put_section(out, "model", model_text);
  put_section(out, "settings", settings);
  put_section(out, "rows", rows);
  put_section(out, "report", report);
  if (gradings) put_section(out, "gradings", *gradings);
  if (observables) put_section(out, "observables", *observables);
  return out;
}

}  // namespace mqm::steps::check
