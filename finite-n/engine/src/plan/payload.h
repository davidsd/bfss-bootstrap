#pragma once
// Step payload sections (docs/FILE_FORMATS.md §11): a payload is a sequence of sections, each a u16 name length, the
// name, a u64 content length and the content (little-endian). One implementation for every step and library.
#include <cstddef>
#include <optional>
#include <string>
#include <vector>

namespace mqm::plan {

// Appends one section. Throws std::length_error for a name longer than 65535 bytes.
void put_section(std::vector<std::byte>& out, const std::string& name, const std::string& content);

// One section written in pieces straight into the payload, for contents too large to hold twice (the elimination's
// solved map at SU(3) L10 is hundreds of MB of text): the header with the length to come, the pieces, then the length.
class SectionWriter {
 public:
  SectionWriter(std::vector<std::byte>& out, const std::string& name);
  void append(const std::string& piece);
  void finish();  // writes the content length; the section is incomplete until then

 private:
  std::vector<std::byte>& out_;
  std::size_t length_at_ = 0, start_ = 0;
};

// The content of the first section called `name`, or nothing. Throws std::runtime_error for a truncated payload
// (`what` names the payload in the message).
std::optional<std::string> find_section(const std::vector<std::byte>& in, const std::string& name,
                                        const std::string& what);

// As find_section, but a missing section throws std::runtime_error.
std::string get_section(const std::vector<std::byte>& in, const std::string& name, const std::string& what);

}  // namespace mqm::plan
