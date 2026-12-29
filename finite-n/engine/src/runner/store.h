#pragma once
// The file store and step output files (docs/FILE_FORMATS.md §2, §3; docs/DESIGN.md §3.3).
#include <cstddef>
#include <filesystem>
#include <optional>
#include <string>
#include <vector>

#include "exact/sha256.h"

namespace mqm::runner {

// MQM_DATA when set, else ~/Documents/mqm_bootstrap_data (docs/FILE_FORMATS.md §2).
std::filesystem::path data_root();

struct InputRef {
  std::string name;       // e.g. "model"
  exact::Digest digest;   // the input's identity (for a model file: the SHA-256 of its bytes)
};

// The header of a step output file (docs/FILE_FORMATS.md §3).
struct Header {
  std::string step;
  std::string version;
  std::string parameters;   // canonical key=value pairs sorted by key, joined by ';'
  std::vector<InputRef> inputs;
  exact::Digest engine;
};

// The identity of an output (docs/FILE_FORMATS.md §3, "Identity"): the SHA-256 of every field of the file before the
// payload length, as written in the file: the magic, the format version, step, version, parameters, input count,
// inputs and engine digest.
exact::Digest identity(const Header& h);

// The engine digest, compiled in at build time: the SHA-256 of the sorted list of engine source files under src/ and
// their contents (docs/FILE_FORMATS.md §3).
exact::Digest engine_digest();

struct Stored {
  std::filesystem::path path;
  exact::Digest identity;
  exact::Digest file_sha256;
  bool reused = false;   // the identity existed already and the file was kept
};

// Writes <store>/<step>/<identity hex>.bin atomically (a temporary file, then a rename), unless that identity exists
// already: then the file is kept, checked against its record's SHA-256, and reused.
Stored write_output(const std::filesystem::path& store, const Header& h, const std::vector<std::byte>& payload);

struct Loaded {
  Header header;
  std::vector<std::byte> payload;
  exact::Digest file_sha256;
};

// Reads and checks a stored output (magic, format version, identity); empty when absent; throws std::runtime_error when
// the file is corrupt.
std::optional<Loaded> read_output(const std::filesystem::path& store, const std::string& step, const exact::Digest& id);

}  // namespace mqm::runner
