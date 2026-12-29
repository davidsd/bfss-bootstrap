#pragma once
// The check step's payload encoding (docs/FILE_FORMATS.md §11.1), kept apart from check_step.cpp so that it needs nothing
// of the model layer but its plain data types. Private to the check step.
#include <array>
#include <cstddef>
#include <string>
#include <vector>

#include "model/expand.h"

namespace mqm::steps::check {

// The settings, canonical: "key=value" pairs sorted by key, joined by ';' (docs/FILE_FORMATS.md §3). Values are exact
// rationals in lowest terms.
std::string canonical_settings(const model::Settings& settings);

// The table of the gate rows: the header "quantity<TAB>kind<TAB>value", then one line per row, each ending in LF.
std::string rows_table(const std::vector<std::array<std::string, 3>>& rows);

// The payload: the sections "model", "settings", "rows" and "report", in this order, then "gradings" when the model
// solves its sign gradings (`gradings` not null: model::gradings_table) and "observables" (model::observables_table).
// Each section is its name (a u16 length and the bytes), a u64 byte length and the bytes, little-endian throughout.
std::vector<std::byte> encode_payload(const std::string& model_text, const std::string& settings,
                                      const std::string& rows, const std::string& report,
                                      const std::string* gradings = nullptr, const std::string* observables = nullptr);

}  // namespace mqm::steps::check
