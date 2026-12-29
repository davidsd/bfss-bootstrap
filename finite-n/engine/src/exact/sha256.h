#pragma once
// SHA-256 through CommonCrypto, a macOS system library (docs/DESIGN.md §10.1; docs/FILE_FORMATS.md §1).
#include <array>
#include <cstddef>
#include <cstdint>
#include <string>
#include <string_view>

namespace mqm::exact {

struct Digest {
  std::array<std::uint8_t, 32> bytes{};
  std::string hex() const;                        // 64 lowercase hexadecimal characters
  static Digest from_hex(std::string_view hex);   // throws std::invalid_argument unless 64 hexadecimal characters
  friend bool operator==(const Digest&, const Digest&) = default;
};

class Sha256 {
 public:
  Sha256();
  void update(const void* data, std::size_t size);
  void update(std::string_view text);
  Digest finish();  // the object may not be used afterwards

 private:
  // Storage for CC_SHA256_CTX, kept opaque so CommonCrypto stays out of this header. The implementation asserts that
  // the context fits.
  alignas(8) unsigned char context_[128];
};

Digest sha256(std::string_view data);

}  // namespace mqm::exact
