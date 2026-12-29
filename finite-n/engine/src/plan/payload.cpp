#include "plan/payload.h"

#include <cstdint>
#include <stdexcept>

namespace mqm::plan {
namespace {

void put_integer(std::vector<std::byte>& out, std::uint64_t value, int width) {
  for (int i = 0; i < width; ++i) out.push_back(static_cast<std::byte>((value >> (8 * i)) & 0xff));
}

std::uint64_t get_integer(const std::vector<std::byte>& in, std::size_t& at, int width, const std::string& what) {
  if (at + static_cast<std::size_t>(width) > in.size()) throw std::runtime_error(what + ": truncated payload");
  std::uint64_t v = 0;
  for (int i = 0; i < width; ++i) v |= static_cast<std::uint64_t>(std::to_integer<unsigned char>(in[at + i])) << (8 * i);
  at += static_cast<std::size_t>(width);
  return v;
}

}  // namespace

void put_section(std::vector<std::byte>& out, const std::string& name, const std::string& content) {
  if (name.size() > 0xffff) throw std::length_error("payload: a section name is too long");
  put_integer(out, name.size(), 2);
  for (const char c : name) out.push_back(static_cast<std::byte>(static_cast<unsigned char>(c)));
  put_integer(out, content.size(), 8);
  for (const char c : content) out.push_back(static_cast<std::byte>(static_cast<unsigned char>(c)));
}

std::optional<std::string> find_section(const std::vector<std::byte>& in, const std::string& name,
                                        const std::string& what) {
  std::size_t at = 0;
  while (at < in.size()) {
    const std::size_t nl = get_integer(in, at, 2, what);
    if (at + nl > in.size()) throw std::runtime_error(what + ": truncated payload");
    const std::string found(reinterpret_cast<const char*>(in.data() + at), nl);
    at += nl;
    const std::size_t cl = get_integer(in, at, 8, what);
    if (at + cl > in.size()) throw std::runtime_error(what + ": truncated payload");
    if (found == name) return std::string(reinterpret_cast<const char*>(in.data() + at), cl);
    at += cl;
  }
  return std::nullopt;
}

std::string get_section(const std::vector<std::byte>& in, const std::string& name, const std::string& what) {
  std::optional<std::string> s = find_section(in, name, what);
  if (!s) throw std::runtime_error(what + ": the payload has no section " + name);
  return *s;
}

}  // namespace mqm::plan

namespace mqm::plan {

SectionWriter::SectionWriter(std::vector<std::byte>& out, const std::string& name) : out_(out) {
  if (name.size() > 0xffff) throw std::length_error("payload: a section name is too long");
  for (int i = 0; i < 2; ++i) out_.push_back(static_cast<std::byte>((name.size() >> (8 * i)) & 0xff));
  for (const char c : name) out_.push_back(static_cast<std::byte>(static_cast<unsigned char>(c)));
  length_at_ = out_.size();
  out_.resize(out_.size() + 8);
  start_ = out_.size();
}

void SectionWriter::append(const std::string& piece) {
  // (build n31: one insert; a push_back a byte before, 1.2 GB of them at SU(4) L10)
  const std::byte* first = reinterpret_cast<const std::byte*>(piece.data());
  out_.insert(out_.end(), first, first + piece.size());
}

void SectionWriter::finish() {
  const std::uint64_t n = out_.size() - start_;
  for (int i = 0; i < 8; ++i) out_[length_at_ + static_cast<std::size_t>(i)] = static_cast<std::byte>((n >> (8 * i)) & 0xff);
}

}  // namespace mqm::plan
