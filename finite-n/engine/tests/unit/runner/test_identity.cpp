// The identity of a step output (docs/FILE_FORMATS.md §3), against a hand-computed SHA-256 of the header fields.
#include <cstdlib>
#include <utility>
#include <string>

#include "exact/sha256.h"
#include "runner/store.h"
#include "testing.h"

using namespace mqm;

namespace {

runner::Header sample() {
  runner::Header h;
  h.step = "check";
  h.version = "one";
  h.parameters = "N=2";
  h.inputs.push_back({"model", exact::Digest::from_hex("ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad")});
  h.engine = exact::Digest::from_hex("000102030405060708090a0b0c0d0e0f101112131415161718191a1b1c1d1e1f");
  return h;
}

}  // namespace

int main() {
  const runner::Header h = sample();

  // The bytes of every field before the payload length, written out by hand: the magic MQMB, the u32 format version 1,
  // then u16 length and bytes for each string, a u16 input count,
  // then for each input its name and 32 digest bytes, then the 32 engine bytes. Little-endian.
  std::string bytes = std::string("MQMB") + std::string("\x01\x00\x00\x00", 4);
  bytes += std::string("\x05\x00", 2) + "check";
  bytes += std::string("\x03\x00", 2) + "one";
  bytes += std::string("\x03\x00", 2) + "N=2";
  bytes += std::string("\x01\x00", 2);
  bytes += std::string("\x05\x00", 2) + "model";
  bytes += std::string(
      "\xba\x78\x16\xbf\x8f\x01\xcf\xea\x41\x41\x40\xde\x5d\xae\x22\x23\xb0\x03\x61\xa3\x96\x17\x7a\x9c\xb4\x10\xff\x61\xf2\x00\x15\xad",
      32);
  for (int i = 0; i < 32; ++i) bytes.push_back(static_cast<char>(i));
  CHECK_EQ(bytes.size(), 98u);

  // The same bytes hashed by `shasum -a 256` outside this program.
  CHECK_EQ(exact::sha256(bytes).hex(), std::string("9491a5cec04626e33e1ffe844692c3bfc9bee5b0ebec58829fa57b650831bccd"));
  CHECK_EQ(runner::identity(h).hex(), std::string("9491a5cec04626e33e1ffe844692c3bfc9bee5b0ebec58829fa57b650831bccd"));
  CHECK(runner::identity(h) == runner::identity(sample()));

  // Every field matters.
  {
    runner::Header c = sample();
    c.step = "plan";
    CHECK(!(runner::identity(c) == runner::identity(h)));
  }
  {
    runner::Header c = sample();
    c.version = "two";
    CHECK(!(runner::identity(c) == runner::identity(h)));
  }
  {
    runner::Header c = sample();
    c.parameters = "N=3";
    CHECK(!(runner::identity(c) == runner::identity(h)));
  }
  {
    runner::Header c = sample();
    c.inputs[0].name = "models";
    CHECK(!(runner::identity(c) == runner::identity(h)));
  }
  {
    runner::Header c = sample();
    c.inputs[0].digest.bytes[31] ^= 1;
    CHECK(!(runner::identity(c) == runner::identity(h)));
  }
  {
    runner::Header c = sample();
    c.inputs.push_back({"extra", c.engine});
    CHECK(!(runner::identity(c) == runner::identity(h)));
  }
  {
    runner::Header c = sample();
    c.engine.bytes[0] ^= 1;
    CHECK(!(runner::identity(c) == runner::identity(h)));
  }
  {
    // Fields do not run into each other: moving a byte from one string to the next changes the identity.
    runner::Header a = sample(), b = sample();
    a.step = "ab";
    a.version = "c";
    b.step = "a";
    b.version = "bc";
    CHECK(!(runner::identity(a) == runner::identity(b)));
  }
  {
    // The order of the inputs is part of the identity.
    runner::Header a = sample(), b = sample();
    a.inputs.push_back({"x", a.engine});
    b.inputs.push_back({"x", b.engine});
    std::swap(b.inputs[0], b.inputs[1]);
    CHECK(!(runner::identity(a) == runner::identity(b)));
  }
  CHECK_THROWS(([] {
    runner::Header c = sample();
    c.parameters = std::string(70000, 'x');
    return runner::identity(c);
  }()));
  return testing::finish("runner_identity");
}
