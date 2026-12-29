// Unit tests for exact::sha256 (docs/FILE_FORMATS.md §1): the standard FIPS 180-2 test vectors.
#include <stdexcept>
#include <string>

#include "check.h"
#include "exact/sha256.h"

using mqm::exact::Digest;
using mqm::exact::Sha256;
using mqm::exact::sha256;

int main() {
  CHECK(sha256("").hex() == "e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855");
  CHECK(sha256("abc").hex() == "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad");
  CHECK(sha256("abcdbcdecdefdefgefghfghighijhijkijkljklmklmnlmnomnopnopq").hex() ==
        "248d6a61d20638b8e5c026930c3e6039a33ce45964ff2167f6ecedd419db06c1");
  CHECK(sha256("abcdefghbcdefghicdefghijdefghijkefghijklfghijklmghijklmnhijklmnoijklmnopjklmnopqklmnopqrlmnopqrsmnopqrstnopqrstu")
            .hex() == "cf5b16a778af8380036ce59e7b0492370b249b11e8f07a51afac45037afee9d1");

  // One million 'a', fed in uneven pieces.
  Sha256 h;
  const std::string piece(997, 'a');
  std::size_t fed = 0;
  while (fed + piece.size() <= 1000000) {
    h.update(piece);
    fed += piece.size();
  }
  h.update(std::string(1000000 - fed, 'a'));
  CHECK(h.finish().hex() == "cdc76e5c9914fb9281a1c7e284d73e67f1809a48a497200e046d39ccc7112cd0");

  // Incremental updates equal one update.
  Sha256 parts;
  parts.update("ab");
  parts.update(std::string("c"));
  parts.update(nullptr, 0);
  CHECK(parts.finish() == sha256("abc"));

  // Hex round trips and rejected text.
  const Digest d = sha256("abc");
  CHECK(Digest::from_hex(d.hex()) == d);
  CHECK(Digest::from_hex("BA7816BF8F01CFEA414140DE5DAE2223B00361A396177A9CB410FF61F20015AD") == d);
  CHECK(d.bytes[0] == 0xba && d.bytes[31] == 0xad);
  CHECK(!(d == sha256("abd")));
  CHECK(Digest().hex() == std::string(64, '0'));
  CHECK_THROWS(Digest::from_hex(d.hex().substr(1)), std::invalid_argument);
  CHECK_THROWS(Digest::from_hex(d.hex() + "0"), std::invalid_argument);
  CHECK_THROWS(Digest::from_hex(std::string(63, '0') + "g"), std::invalid_argument);
  CHECK_THROWS(Digest::from_hex(std::string(63, '0') + " "), std::invalid_argument);
  CHECK_THROWS(Digest::from_hex(""), std::invalid_argument);
  return exact_test::finish("exact_sha256");
}
