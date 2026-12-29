// SHA-256 through CommonCrypto, a macOS system library (docs/DESIGN.md §10.1; docs/FILE_FORMATS.md §1); elsewhere
// through OpenSSL's libcrypto, with the same digests.
#include "exact/sha256.h"

#if defined(__APPLE__)
#include <CommonCrypto/CommonDigest.h>
#else
#define OPENSSL_SUPPRESS_DEPRECATED  // SHA256_Init etc.: deprecated in OpenSSL 3 in favour of EVP, still provided
#include <openssl/sha.h>
#define CC_SHA256_DIGEST_LENGTH SHA256_DIGEST_LENGTH
#define CC_SHA256_CTX SHA256_CTX
#define CC_SHA256_Init SHA256_Init
#define CC_SHA256_Update SHA256_Update
#define CC_SHA256_Final SHA256_Final
using CC_LONG = std::size_t;
#endif

#include <algorithm>
#include <new>
#include <stdexcept>

namespace mqm::exact {

namespace {

static_assert(CC_SHA256_DIGEST_LENGTH == 32);

CC_SHA256_CTX* context_of(unsigned char* storage) { return std::launder(reinterpret_cast<CC_SHA256_CTX*>(storage)); }

int hex_value(char c) noexcept {
  if (c >= '0' && c <= '9') return c - '0';
  if (c >= 'a' && c <= 'f') return c - 'a' + 10;
  if (c >= 'A' && c <= 'F') return c - 'A' + 10;
  return -1;
}

}  // namespace

std::string Digest::hex() const {
  static constexpr char kDigits[] = "0123456789abcdef";
  std::string out(64, '0');
  for (std::size_t k = 0; k < bytes.size(); ++k) {
    out[2 * k] = kDigits[bytes[k] >> 4];
    out[2 * k + 1] = kDigits[bytes[k] & 15];
  }
  return out;
}

Digest Digest::from_hex(std::string_view hex) {
  if (hex.size() != 64) throw std::invalid_argument("Digest::from_hex: not 64 hexadecimal characters");
  Digest d;
  for (std::size_t k = 0; k < 32; ++k) {
    const int hi = hex_value(hex[2 * k]);
    const int lo = hex_value(hex[2 * k + 1]);
    if (hi < 0 || lo < 0) throw std::invalid_argument("Digest::from_hex: not 64 hexadecimal characters");
    d.bytes[k] = static_cast<std::uint8_t>(hi * 16 + lo);
  }
  return d;
}

Sha256::Sha256() {
  static_assert(sizeof(CC_SHA256_CTX) <= sizeof(context_), "CC_SHA256_CTX does not fit");
  static_assert(alignof(CC_SHA256_CTX) <= 8, "CC_SHA256_CTX needs a stronger alignment");
  CC_SHA256_CTX* ctx = new (context_) CC_SHA256_CTX;
  CC_SHA256_Init(ctx);
}

void Sha256::update(const void* data, std::size_t size) {
  const auto* bytes = static_cast<const unsigned char*>(data);
  CC_SHA256_CTX* ctx = context_of(context_);
  // CC_LONG is 32 bits: feed large inputs in pieces.
  constexpr std::size_t kPiece = std::size_t{1} << 30;
  while (size > 0) {
    const std::size_t n = std::min(size, kPiece);
    CC_SHA256_Update(ctx, bytes, static_cast<CC_LONG>(n));
    bytes += n;
    size -= n;
  }
}

void Sha256::update(std::string_view text) { update(text.data(), text.size()); }

Digest Sha256::finish() {
  Digest d;
  CC_SHA256_Final(d.bytes.data(), context_of(context_));
  return d;
}

Digest sha256(std::string_view data) {
  Sha256 h;
  h.update(data);
  return h.finish();
}

}  // namespace mqm::exact
