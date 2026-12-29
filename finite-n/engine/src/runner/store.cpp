// The file store and step output files (docs/FILE_FORMATS.md §2, §3; docs/DESIGN.md §3.3).
#include "runner/store.h"

#include <fcntl.h>
#include <pwd.h>
#include <unistd.h>

#include <atomic>
#include <cerrno>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iterator>
#include <stdexcept>
#include <string_view>
#include <system_error>
#include <utility>

#include "runner/json.h"

namespace mqm::runner {

namespace fs = std::filesystem;

namespace {

constexpr std::uint32_t kFormatVersion = 1;
constexpr char kMagic[4] = {'M', 'Q', 'M', 'B'};

// ---- little-endian writing --------------------------------------------------------------------------------------

void put_bytes(std::vector<std::byte>& out, const void* data, std::size_t size) {
  const auto* p = static_cast<const std::byte*>(data);
  out.insert(out.end(), p, p + size);
}

void put_u16(std::vector<std::byte>& out, std::uint16_t v) {
  for (int i = 0; i < 2; ++i) out.push_back(static_cast<std::byte>((v >> (8 * i)) & 0xff));
}
void put_u32(std::vector<std::byte>& out, std::uint32_t v) {
  for (int i = 0; i < 4; ++i) out.push_back(static_cast<std::byte>((v >> (8 * i)) & 0xff));
}
void put_u64(std::vector<std::byte>& out, std::uint64_t v) {
  for (int i = 0; i < 8; ++i) out.push_back(static_cast<std::byte>((v >> (8 * i)) & 0xff));
}

void put_string(std::vector<std::byte>& out, const std::string& s) {
  if (s.size() > 0xffff) throw std::length_error("store: a header string is longer than 65535 bytes");
  put_u16(out, static_cast<std::uint16_t>(s.size()));
  put_bytes(out, s.data(), s.size());
}

void put_digest(std::vector<std::byte>& out, const exact::Digest& d) { put_bytes(out, d.bytes.data(), d.bytes.size()); }

// Every field of the file before the payload length: magic, format version, step, version, parameters, inputs, engine.
// The identity hashes exactly these bytes (docs/FILE_FORMATS.md §3).
std::vector<std::byte> header_fields(const Header& h) {
  std::vector<std::byte> out;
  put_bytes(out, kMagic, sizeof kMagic);
  put_u32(out, kFormatVersion);
  put_string(out, h.step);
  put_string(out, h.version);
  put_string(out, h.parameters);
  if (h.inputs.size() > 0xffff) throw std::length_error("store: more than 65535 inputs");
  put_u16(out, static_cast<std::uint16_t>(h.inputs.size()));
  for (const InputRef& in : h.inputs) {
    put_string(out, in.name);
    put_digest(out, in.digest);
  }
  put_digest(out, h.engine);
  return out;
}

exact::Digest sha256_of(const std::vector<std::byte>& bytes) {
  exact::Sha256 sha;
  sha.update(bytes.data(), bytes.size());
  return sha.finish();
}

// ---- reading, with bounds checks --------------------------------------------------------------------------------

[[noreturn]] void corrupt(const fs::path& path, const std::string& why) {
  throw std::runtime_error("corrupt step output " + path.string() + ": " + why);
}

class Cursor {
 public:
  Cursor(const std::vector<std::byte>& bytes, const fs::path& path) : bytes_(bytes), path_(path) {}
  std::size_t position() const { return pos_; }
  std::size_t remaining() const { return bytes_.size() - pos_; }
  const std::byte* take(std::size_t n) {
    if (n > remaining()) corrupt(path_, "the file is truncated");
    const std::byte* p = bytes_.data() + pos_;
    pos_ += n;
    return p;
  }
  std::uint64_t unsigned_value(int width) {
    const std::byte* p = take(static_cast<std::size_t>(width));
    std::uint64_t v = 0;
    for (int i = 0; i < width; ++i) v |= static_cast<std::uint64_t>(std::to_integer<unsigned>(p[i])) << (8 * i);
    return v;
  }
  std::string string() {
    const std::size_t n = static_cast<std::size_t>(unsigned_value(2));
    const std::byte* p = take(n);
    return std::string(reinterpret_cast<const char*>(p), n);
  }
  exact::Digest digest() {
    exact::Digest d;
    std::memcpy(d.bytes.data(), take(d.bytes.size()), d.bytes.size());
    return d;
  }

 private:
  const std::vector<std::byte>& bytes_;
  const fs::path& path_;
  std::size_t pos_ = 0;
};

std::vector<std::byte> read_file(const fs::path& path) {
  std::ifstream in(path, std::ios::binary);
  if (!in) throw std::runtime_error("cannot read " + path.string());
  in.seekg(0, std::ios::end);
  const std::streamoff size = in.tellg();
  in.seekg(0, std::ios::beg);
  std::vector<std::byte> bytes(static_cast<std::size_t>(size));
  if (size > 0) in.read(reinterpret_cast<char*>(bytes.data()), size);
  if (!in) throw std::runtime_error("cannot read " + path.string());
  return bytes;
}

fs::path output_path(const fs::path& store, const std::string& step, const exact::Digest& id) {
  return store / step / (id.hex() + ".bin");
}

// The whole-file SHA-256 values that the records of <data_root>/records name for an output identity (status ok or
// reused). Written by record.cpp with the keys "output" and "file_sha256" next to each other.
std::vector<exact::Digest> recorded_file_digests(const exact::Digest& id) {
  std::vector<exact::Digest> found;
  std::error_code ec;
  const fs::path dir = data_root() / "records";
  if (!fs::is_directory(dir, ec)) return found;
  const std::string needle =
      json::quote("output") + ": " + json::quote(id.hex()) + ", " + json::quote("file_sha256") + ": " + json::kQuote;
  const std::string ok_status = json::quote("status") + ": " + json::quote("ok");
  const std::string reused_status = json::quote("status") + ": " + json::quote("reused");
  for (const fs::directory_entry& entry : fs::directory_iterator(dir, ec)) {
    if (entry.path().extension() != ".jsonl") continue;
    std::ifstream in(entry.path());
    std::string line;
    while (std::getline(in, line)) {
      const std::size_t at = line.find(needle);
      if (at == std::string::npos) continue;
      if (line.find(ok_status) == std::string::npos && line.find(reused_status) == std::string::npos)
        continue;
      const std::size_t start = at + needle.size();
      if (line.size() < start + 64) continue;
      try {
        found.push_back(exact::Digest::from_hex(std::string_view(line).substr(start, 64)));
      } catch (const std::invalid_argument&) {
      }
    }
  }
  return found;
}

std::atomic<unsigned> g_temporary_counter{0};

void write_all(int fd, const void* data, std::size_t size, const fs::path& path) {
  const char* p = static_cast<const char*>(data);
  while (size > 0) {
    const ssize_t n = ::write(fd, p, size);
    if (n < 0) {
      if (errno == EINTR) continue;
      throw std::runtime_error("cannot write " + path.string() + ": " + std::strerror(errno));
    }
    p += n;
    size -= static_cast<std::size_t>(n);
  }
}

}  // namespace

fs::path data_root() {
  const char* env = std::getenv("MQM_DATA");
  if (env != nullptr && *env != '\0') return fs::path(env);
  const char* home = std::getenv("HOME");
  std::string h;
  if (home != nullptr) h = home;
  if (h.empty()) {
    const passwd* pw = ::getpwuid(::getuid());
    if (pw != nullptr && pw->pw_dir != nullptr) h = pw->pw_dir;
  }
  return fs::path(h) / "Documents" / "mqm_bootstrap_data";
}

exact::Digest identity(const Header& h) { return sha256_of(header_fields(h)); }

Stored write_output(const fs::path& store, const Header& h, const std::vector<std::byte>& payload) {
  const exact::Digest id = identity(h);
  const fs::path dir = store / h.step;
  const fs::path path = output_path(store, h.step, id);

  std::error_code ec;
  if (fs::exists(path, ec)) {
    // The identity exists: keep the file, after checking it.
    const std::optional<Loaded> existing = read_output(store, h.step, id);
    return Stored{path, id, existing->file_sha256, true};
  }

  std::vector<std::byte> file = header_fields(h);
  put_u64(file, static_cast<std::uint64_t>(payload.size()));
  file.insert(file.end(), payload.begin(), payload.end());
  const exact::Digest file_digest = sha256_of(file);

  fs::create_directories(dir);
  const fs::path temporary =
      dir / (id.hex() + ".bin.tmp." + std::to_string(::getpid()) + "." + std::to_string(g_temporary_counter++));
  const int fd = ::open(temporary.c_str(), O_WRONLY | O_CREAT | O_EXCL, 0644);
  if (fd < 0) throw std::runtime_error("cannot create " + temporary.string() + ": " + std::strerror(errno));
  try {
    write_all(fd, file.data(), file.size(), temporary);
    if (::fsync(fd) != 0) throw std::runtime_error("cannot sync " + temporary.string() + ": " + std::strerror(errno));
  } catch (...) {
    ::close(fd);
    fs::remove(temporary, ec);
    throw;
  }
  if (::close(fd) != 0) {
    fs::remove(temporary, ec);
    throw std::runtime_error("cannot close " + temporary.string() + ": " + std::strerror(errno));
  }
  fs::rename(temporary, path, ec);
  if (ec) {
    fs::remove(temporary, ec);
    throw std::runtime_error("cannot rename " + temporary.string() + " to " + path.string());
  }
  return Stored{path, id, file_digest, false};
}

std::optional<Loaded> read_output(const fs::path& store, const std::string& step, const exact::Digest& id) {
  const fs::path path = output_path(store, step, id);
  std::error_code ec;
  if (!fs::exists(path, ec)) return std::nullopt;
  const std::vector<std::byte> bytes = read_file(path);
  Cursor c(bytes, path);

  const std::byte* magic = c.take(sizeof kMagic);
  if (std::memcmp(magic, kMagic, sizeof kMagic) != 0) corrupt(path, "bad magic");
  const std::uint64_t version = c.unsigned_value(4);
  if (version != kFormatVersion) corrupt(path, "unsupported format version " + std::to_string(version));

  Loaded loaded;
  const std::size_t fields_begin = 0;
  loaded.header.step = c.string();
  loaded.header.version = c.string();
  loaded.header.parameters = c.string();
  const std::size_t count = static_cast<std::size_t>(c.unsigned_value(2));
  for (std::size_t i = 0; i < count; ++i) {
    InputRef in;
    in.name = c.string();
    in.digest = c.digest();
    loaded.header.inputs.push_back(std::move(in));
  }
  loaded.header.engine = c.digest();
  const std::size_t fields_end = c.position();
  const std::uint64_t payload_size = c.unsigned_value(8);
  if (payload_size != c.remaining()) corrupt(path, "the payload length does not match the file size");

  exact::Sha256 sha;
  sha.update(bytes.data() + fields_begin, fields_end - fields_begin);
  if (!(sha.finish() == id)) corrupt(path, "the header does not hash to the file name");
  if (loaded.header.step != step) corrupt(path, "the file holds the output of step " + loaded.header.step);

  const std::byte* payload = c.take(static_cast<std::size_t>(payload_size));
  loaded.payload.assign(payload, payload + payload_size);
  loaded.file_sha256 = sha256_of(bytes);
  for (const exact::Digest& recorded : recorded_file_digests(id))
    if (!(recorded == loaded.file_sha256)) corrupt(path, "the file's SHA-256 differs from the record's");
  return loaded;
}

}  // namespace mqm::runner
