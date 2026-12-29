// The payload of the check step (docs/FILE_FORMATS.md §11.1): its sections, in order, with exact lengths.
#include <array>
#include <cstdint>
#include <string>
#include <utility>
#include <vector>

#include "exact/rational.h"
#include "steps/check/payload.h"
#include "testing.h"

using namespace mqm;

namespace {

struct Section {
  std::string name;
  std::string content;
};

// Parses a payload: name (u16 length, bytes), u64 length, bytes; little-endian. `ok` is false when it does not fill the
// payload exactly.
std::vector<Section> parse(const std::vector<std::byte>& payload, bool& ok) {
  std::vector<Section> sections;
  std::size_t pos = 0;
  ok = true;
  const auto integer = [&](int width) {
    std::uint64_t v = 0;
    if (payload.size() - pos < static_cast<std::size_t>(width)) {
      ok = false;
      return v;
    }
    for (int i = 0; i < width; ++i) v |= static_cast<std::uint64_t>(std::to_integer<unsigned>(payload[pos + static_cast<std::size_t>(i)])) << (8 * i);
    pos += static_cast<std::size_t>(width);
    return v;
  };
  const auto text = [&](std::uint64_t n) {
    if (payload.size() - pos < n) {
      ok = false;
      return std::string();
    }
    std::string s(reinterpret_cast<const char*>(payload.data() + pos), static_cast<std::size_t>(n));
    pos += static_cast<std::size_t>(n);
    return s;
  };
  while (ok && pos < payload.size()) {
    Section s;
    s.name = text(integer(2));
    const std::uint64_t n = integer(8);
    s.content = text(n);
    sections.push_back(std::move(s));
  }
  return sections;
}

model::Settings settings_of(std::vector<std::pair<std::string, exact::Rational>> values) {
  model::Settings s;
  s.values = std::move(values);
  return s;
}

}  // namespace

int main() {
  using steps::check::canonical_settings;
  using steps::check::encode_payload;
  using steps::check::rows_table;

  // Settings: sorted by key, joined by ';', exact values in lowest terms.
  CHECK_EQ(canonical_settings(settings_of({})), std::string());
  CHECK_EQ(canonical_settings(settings_of({{"N", 2}})), std::string("N=2"));
  CHECK_EQ(canonical_settings(settings_of({{"d", 3}, {"N", 2}, {"a", exact::Rational::parse("14/6")}})),
           std::string("N=2;a=7/3;d=3"));
  CHECK_EQ(canonical_settings(settings_of({{"N", 2}, {"a", exact::Rational::parse("14/6")}, {"d", 3}})),
           canonical_settings(settings_of({{"a", exact::Rational::parse("7/3")}, {"d", 3}, {"N", 2}})));
  CHECK_EQ(canonical_settings(settings_of({{"m", exact::Rational::parse("-1/2")}})), std::string("m=-1/2"));

  // The rows table: a header and one line per row.
  CHECK_EQ(rows_table({}), std::string("quantity\tkind\tvalue\n"));
  CHECK_EQ(rows_table({{"check@closure", "exact", "verified"}, {"check@symmetry_audit", "exact", "extra:3"}}),
           std::string("quantity\tkind\tvalue\ncheck@closure\texact\tverified\ncheck@symmetry_audit\texact\textra:3\n"));

  // The payload: the four sections in order with exact lengths, and nothing else.
  const char raw_model[] = "model x\n# bytes \x00\xff\n";
  const std::string model_text(raw_model, sizeof raw_model - 1);
  const std::string settings = "N=2";
  const std::string rows = rows_table({{"check@closure", "exact", "verified"},
                                       {"check@hermiticity", "exact", "verified"},
                                       {"check@symmetries", "exact", "certified"},
                                       {"check@symmetry_audit", "exact", "complete"}});
  const std::string report = "closure {Q[p], Q[q]}: ok\nantiunitary K0: ok\n";
  const std::vector<std::byte> payload = encode_payload(model_text, settings, rows, report);

  bool ok = false;
  const std::vector<Section> sections = parse(payload, ok);
  CHECK(ok);
  CHECK_EQ(sections.size(), 4u);
  if (sections.size() == 4) {
    CHECK_EQ(sections[0].name, std::string("model"));
    CHECK_EQ(sections[1].name, std::string("settings"));
    CHECK_EQ(sections[2].name, std::string("rows"));
    CHECK_EQ(sections[3].name, std::string("report"));
    CHECK_EQ(sections[0].content, model_text);
    CHECK_EQ(sections[1].content, settings);
    CHECK_EQ(sections[2].content, rows);
    CHECK_EQ(sections[3].content, report);
  }
  // The total length is the sum of 2 + name + 8 + content over the sections.
  CHECK_EQ(payload.size(), (2 + 5 + 8 + model_text.size()) + (2 + 8 + 8 + settings.size()) + (2 + 4 + 8 + rows.size()) +
                               (2 + 6 + 8 + report.size()));
  // The first bytes, by hand: u16 5, "model", u64 length of the model text, little-endian.
  CHECK(std::to_integer<int>(payload[0]) == 5 && std::to_integer<int>(payload[1]) == 0);
  CHECK(std::to_integer<int>(payload[2]) == 'm' && std::to_integer<int>(payload[6]) == 'l');
  CHECK(std::to_integer<int>(payload[7]) == static_cast<int>(model_text.size()) && std::to_integer<int>(payload[8]) == 0);
  for (int i = 9; i < 15; ++i) CHECK(std::to_integer<int>(payload[static_cast<std::size_t>(i)]) == 0);

  // The payload is a function of the inputs: encoding twice gives the same bytes, and a change in any input changes them.
  CHECK(encode_payload(model_text, settings, rows, report) == payload);
  CHECK(!(encode_payload(model_text + "x", settings, rows, report) == payload));
  CHECK(!(encode_payload(model_text, "N=3", rows, report) == payload));
  CHECK(!(encode_payload(model_text, settings, rows + "x", report) == payload));
  CHECK(!(encode_payload(model_text, settings, rows, "") == payload));
  // Empty content is still four sections.
  {
    const std::vector<std::byte> empty = encode_payload("", "", "", "");
    CHECK_EQ(empty.size(), static_cast<std::size_t>((2 + 5 + 8) + (2 + 8 + 8) + (2 + 4 + 8) + (2 + 6 + 8)));
    const std::vector<Section> s = parse(empty, ok);
    CHECK(ok && s.size() == 4);
  }
  return testing::finish("runner_check_payload");
}
