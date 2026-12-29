// The file store: the file layout, atomic writes, reuse of an existing identity, and corrupt files (docs/FILE_FORMATS.md
// §3, §4).
#include <sys/stat.h>

#include <cstdlib>
#include <fstream>
#include <iterator>
#include <string>
#include <vector>

#include "exact/sha256.h"
#include "runner/record.h"
#include "runner/store.h"
#include "testing.h"

using namespace mqm;
namespace fs = std::filesystem;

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

std::vector<std::byte> bytes_of(const std::string& s) {
  std::vector<std::byte> out;
  for (const char c : s) out.push_back(static_cast<std::byte>(static_cast<unsigned char>(c)));
  return out;
}

std::string read_all(const fs::path& p) {
  std::ifstream in(p, std::ios::binary);
  return std::string(std::istreambuf_iterator<char>(in), std::istreambuf_iterator<char>());
}

void write_all(const fs::path& p, const std::string& content) {
  std::ofstream out(p, std::ios::binary | std::ios::trunc);
  out.write(content.data(), static_cast<std::streamsize>(content.size()));
}

std::size_t entries_in(const fs::path& dir) {
  std::size_t n = 0;
  for (const auto& e : fs::directory_iterator(dir)) {
    (void)e;
    ++n;
  }
  return n;
}

}  // namespace

int main(int argc, char** argv) {
  const fs::path work = testing::fresh_directory(argc, argv);
  setenv("MQM_DATA", (work / "data").c_str(), 1);
  const fs::path store = work / "store";

  // The file of a three-byte payload, written out by hand: "MQMB", the u32 format version 1, the header fields, the u64
  // payload length, the payload. Its SHA-256 was computed by `shasum -a 256`, outside this program.
  std::string expected = std::string("MQMB") + std::string("\x01\x00\x00\x00", 4);
  expected += std::string("\x05\x00", 2) + "check" + std::string("\x03\x00", 2) + "one" + std::string("\x03\x00", 2) + "N=2";
  expected += std::string("\x01\x00", 2) + std::string("\x05\x00", 2) + "model";
  expected += std::string(
      "\xba\x78\x16\xbf\x8f\x01\xcf\xea\x41\x41\x40\xde\x5d\xae\x22\x23\xb0\x03\x61\xa3\x96\x17\x7a\x9c\xb4\x10\xff\x61\xf2\x00\x15\xad",
      32);
  for (int i = 0; i < 32; ++i) expected.push_back(static_cast<char>(i));
  expected += std::string("\x03\x00\x00\x00\x00\x00\x00\x00", 8) + "XYZ";
  CHECK_EQ(expected.size(), 109u);

  const runner::Header h = sample();
  const runner::Stored first = runner::write_output(store, h, bytes_of("XYZ"));
  const std::string id_hex = "9491a5cec04626e33e1ffe844692c3bfc9bee5b0ebec58829fa57b650831bccd";
  CHECK_EQ(first.identity.hex(), id_hex);
  CHECK(first.identity == exact::sha256(std::string_view(expected).substr(0, 98)));   // everything before the payload length
  CHECK(first.path == store / "check" / (id_hex + ".bin"));
  CHECK(!first.reused);
  CHECK_EQ(read_all(first.path), expected);
  CHECK_EQ(first.file_sha256.hex(), std::string("c656bad23dec9d8b75159ce42d6fec75f7c6704db47c0e523b6ee5e7849033dd"));
  // Atomic write: nothing but the finished file is left in the directory.
  CHECK_EQ(entries_in(store / "check"), 1u);

  // Reading it back.
  {
    const auto loaded = runner::read_output(store, "check", first.identity);
    CHECK(loaded.has_value());
    if (loaded) {
      CHECK_EQ(loaded->header.step, h.step);
      CHECK_EQ(loaded->header.version, h.version);
      CHECK_EQ(loaded->header.parameters, h.parameters);
      CHECK_EQ(loaded->header.inputs.size(), 1u);
      CHECK_EQ(loaded->header.inputs[0].name, std::string("model"));
      CHECK(loaded->header.inputs[0].digest == h.inputs[0].digest);
      CHECK(loaded->header.engine == h.engine);
      CHECK(loaded->payload == bytes_of("XYZ"));
      CHECK(loaded->file_sha256 == first.file_sha256);
    }
  }
  // Absent: nothing, not an error.
  {
    exact::Digest other = first.identity;
    other.bytes[0] ^= 1;
    CHECK(!runner::read_output(store, "check", other).has_value());
    CHECK(!runner::read_output(store, "plan", first.identity).has_value());
    CHECK(!runner::read_output(work / "no_such_store", "check", first.identity).has_value());
  }

  // Reuse: the same identity keeps the file, whatever payload the caller offers.
  {
    struct stat before {};
    ::stat(first.path.c_str(), &before);
    const runner::Stored again = runner::write_output(store, h, bytes_of("a different payload"));
    struct stat after {};
    ::stat(first.path.c_str(), &after);
    CHECK(again.reused);
    CHECK(again.path == first.path);
    CHECK(again.identity == first.identity);
    CHECK(again.file_sha256 == first.file_sha256);
    CHECK_EQ(read_all(first.path), expected);
    CHECK(before.st_ino == after.st_ino);
    CHECK(before.st_mtime == after.st_mtime);
    CHECK_EQ(entries_in(store / "check"), 1u);
  }
  // A different identity is a different file.
  {
    runner::Header other = h;
    other.parameters = "N=3";
    const runner::Stored second = runner::write_output(store, other, bytes_of("XYZ"));
    CHECK(!second.reused);
    CHECK(!(second.identity == first.identity));
    CHECK(second.path != first.path);
    CHECK_EQ(entries_in(store / "check"), 2u);
  }
  // Several inputs, no input, an empty payload, and a large payload all round-trip.
  {
    runner::Header many = h;
    many.step = "plan";
    many.inputs = {{"a", h.engine}, {"b", h.inputs[0].digest}, {"c", h.engine}};
    std::vector<std::byte> big(3 << 20);
    for (std::size_t i = 0; i < big.size(); ++i) big[i] = static_cast<std::byte>((i * 2654435761u) >> 24);
    const runner::Stored s = runner::write_output(store, many, big);
    const auto loaded = runner::read_output(store, "plan", s.identity);
    CHECK(loaded.has_value() && loaded->payload == big);
    CHECK(loaded.has_value() && loaded->header.inputs.size() == 3 && loaded->header.inputs[1].name == "b");

    runner::Header none = h;
    none.step = "keys";
    none.inputs.clear();
    const runner::Stored e = runner::write_output(store, none, {});
    const auto empty = runner::read_output(store, "keys", e.identity);
    CHECK(empty.has_value() && empty->payload.empty() && empty->header.inputs.empty());
  }
  // A partial temporary file is not an output.
  {
    runner::Header partial = h;
    partial.version = "partial";
    const exact::Digest id = runner::identity(partial);
    write_all(store / "check" / (id.hex() + ".bin.tmp.1.1"), "MQMB half a file");
    CHECK(!runner::read_output(store, "check", id).has_value());
    const runner::Stored s = runner::write_output(store, partial, bytes_of("done"));
    CHECK(!s.reused);
    CHECK(runner::read_output(store, "check", id).has_value());
  }

  // Corrupt files are detected on read.
  {
    const fs::path file = first.path;
    const auto corrupt_read = [&](const std::string& content) {
      write_all(file, content);
      bool threw = false;
      try {
        runner::read_output(store, "check", first.identity);
      } catch (const std::runtime_error&) {
        threw = true;
      }
      return threw;
    };
    const auto flipped = [&](std::size_t at) {
      std::string c = expected;
      c[at] = static_cast<char>(c[at] ^ 0x01);
      return c;
    };
    CHECK(corrupt_read(flipped(0)));                                  // magic
    CHECK(corrupt_read(flipped(4)));                                  // format version
    CHECK(corrupt_read(flipped(8 + 2 + 1)));                          // the step name: a different header
    CHECK(corrupt_read(flipped(8 + 2 + 5 + 2 + 3 + 2 + 1)));          // the parameters
    CHECK(corrupt_read(flipped(8 + 2 + 5 + 2 + 3 + 2 + 3 + 2 + 2 + 5 + 3)));   // an input digest
    CHECK(corrupt_read(flipped(expected.size() - 3 - 8)));            // the payload length
    CHECK(corrupt_read(expected.substr(0, expected.size() - 1)));     // truncated in the payload
    CHECK(corrupt_read(expected.substr(0, 100)));                     // truncated in the header
    CHECK(corrupt_read(expected.substr(0, 5)));
    CHECK(corrupt_read(std::string()));
    CHECK(corrupt_read(expected + "x"));                              // trailing bytes
    write_all(file, expected);
    CHECK(runner::read_output(store, "check", first.identity).has_value());

    // The file renamed to another identity is no longer the same file.
    exact::Digest wrong = first.identity;
    wrong.bytes[5] ^= 0x10;
    fs::copy_file(file, store / "check" / (wrong.hex() + ".bin"));
    CHECK_THROWS(runner::read_output(store, "check", wrong));
    // ... nor is it the output of another step.
    fs::create_directories(store / "plan");
    fs::copy_file(file, store / "plan" / (first.identity.hex() + ".bin"));
    CHECK_THROWS(runner::read_output(store, "plan", first.identity));
  }

  // A damaged payload keeps the structure; the record's SHA-256 catches it. Without a record there is nothing to compare.
  {
    const fs::path file = first.path;
    std::string damaged = expected;
    damaged[damaged.size() - 1] = 'Q';
    write_all(file, damaged);
    CHECK(runner::read_output(store, "check", first.identity).has_value());
    runner::Record r;
    r.step = "check";
    r.version = "one";
    r.parameters = "N=2";
    r.inputs = {{"model", h.inputs[0].digest}};
    r.output = first.identity;
    r.file_sha256 = first.file_sha256;
    r.status = "ok";
    runner::append_record(runner::data_root(), r);
    CHECK_THROWS(runner::read_output(store, "check", first.identity));
    CHECK_THROWS(runner::write_output(store, h, bytes_of("XYZ")));
    write_all(file, expected);
    CHECK(runner::read_output(store, "check", first.identity).has_value());
    CHECK(runner::write_output(store, h, bytes_of("XYZ")).reused);
    // A record of a failed run does not count.
    r.status = "failed";
    r.file_sha256 = exact::sha256("something else");
    runner::append_record(runner::data_root(), r);
    CHECK(runner::read_output(store, "check", first.identity).has_value());
  }

  // data_root: MQM_DATA wins.
  CHECK(runner::data_root() == work / "data");
  unsetenv("MQM_DATA");
  CHECK(runner::data_root().filename() == "mqm_bootstrap_data");
  return testing::finish("runner_store");
}
