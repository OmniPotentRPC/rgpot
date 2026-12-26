// MIT License
// Copyright 2023--present rgpot developers

#include "rgpot/nlist/LinkcellClient.hpp"

#include "rgpot/nlist/ImageRows.hpp"
#include "rgpot/nlist/MultiImage.hpp"
#include "rgpot/nlist/ReducedCell.hpp"
#include "rgpot/plugin/DynLib.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <exception>
#include <limits>
#include <memory>
#include <mutex>
#include <stdexcept>
#include <string>
#include <vector>
#if defined(__APPLE__)
#include <pthread.h>
#endif

namespace rgpot::nlist {

namespace {

#if defined(__APPLE__)
// Readable through thread exit: the bool has no destructor. Set by the
// kept-table destructor before it deletes those tables, and from the
// pthread-key destructor below.
thread_local bool g_linkcell_exiting = false;
pthread_key_t g_linkcell_exit_key = 0;

void mark_linkcell_exit(void *) {
  g_linkcell_exiting = true;
  detail::setImageLibraryRetireHook(
      []() noexcept { return g_linkcell_exiting; });
}

void arm_linkcell_exit_key() noexcept {
  // Apple runs dynamic key destructors oldest key first, and C++ and
  // Rust thread-locals are destroyed from a key dyld creates at startup.
  // This key, created on the first search, therefore fires after those.
  // It covers destructors of newer keys and of later passes. The kept
  // tables are covered by KeptExit, whose key predates the first search.
  static std::once_flag once;
  std::call_once(once, [] {
    pthread_key_t key = 0;
    if (pthread_key_create(&key, mark_linkcell_exit) == 0)
      g_linkcell_exit_key = key;
  });
  if (g_linkcell_exit_key == 0)
    return;
  if (pthread_getspecific(g_linkcell_exit_key) == nullptr)
    pthread_setspecific(g_linkcell_exit_key, &g_linkcell_exit_key);
}
#endif

namespace dynlib = rgpot::plugin::dynlib;

/// One place the loader looks, and what it is called in a message.
struct Candidate {
  std::string source;
  std::string path;
};

struct Loaded {
  dynlib::Handle handle{};
  lc_row_ops ops{};
  lc_abi abi{};
  std::string path;
  std::string version;
};

struct State {
  std::mutex mutex;
  std::string explicit_path;
  bool loaded = false;
  Loaded library;
};

State &state() {
  // The library stays loaded for the life of the process: lists built
  // from it may be destroyed after any static of this file.
  static State *const shared = new State;
  return *shared;
}

/// The directory of the image that holds this function, with a trailing
/// separator, or empty when the platform cannot say.
std::string ownDirectory() {
#ifdef _WIN32
  HMODULE module = nullptr;
  if (!GetModuleHandleExA(GET_MODULE_HANDLE_EX_FLAG_FROM_ADDRESS |
                              GET_MODULE_HANDLE_EX_FLAG_UNCHANGED_REFCOUNT,
                          reinterpret_cast<LPCSTR>(&state), &module)) {
    return {};
  }
  char buffer[MAX_PATH];
  const DWORD len = GetModuleFileNameA(module, buffer, MAX_PATH);
  if (len == 0 || len >= MAX_PATH) {
    return {};
  }
  std::string path(buffer, len);
#else
  Dl_info info{};
  if (dladdr(reinterpret_cast<void *>(&state), &info) == 0 ||
      info.dli_fname == nullptr) {
    return {};
  }
  std::string path(info.dli_fname);
#endif
  const auto slash = path.find_last_of("/\\");
  if (slash == std::string::npos) {
    return {};
  }
  return path.substr(0, slash + 1);
}

std::string libraryFileName() {
#ifdef _WIN32
  return std::string("linkcell") + dynlib::so_extension();
#else
  return std::string("liblinkcell") + dynlib::so_extension();
#endif
}

std::vector<Candidate> candidates(const std::string &explicit_path) {
  std::vector<Candidate> list;
  if (!explicit_path.empty()) {
    list.push_back({"setLinkcellLibrary", explicit_path});
  }
  if (const char *env = std::getenv(kLinkcellLibraryEnv);
      env != nullptr && env[0] != '\0') {
    list.push_back({kLinkcellLibraryEnv, env});
  }
  const std::string dir = ownDirectory();
  if (!dir.empty()) {
    list.push_back({"beside librgpot", dir + libraryFileName()});
  }
#ifdef RGPOT_INSTALL_LIBDIR
  // A relocating package manager rewrites the prefix inside the binary and
  // pads it with zeros, so the length is read when the program runs.
  const char *const volatile installed = RGPOT_INSTALL_LIBDIR;
  if (const std::string lib = installed; lib != dir) {
    list.push_back({"installed with rgpot", lib + libraryFileName()});
  }
#endif
  return list;
}

std::string stamp(const lc_abi &abi) {
  return std::to_string(abi.major) + "." + std::to_string(abi.minor) + "." +
         std::to_string(abi.layout_revision);
}

constexpr lc_abi kHeaderAbi{static_cast<std::uint32_t>(sizeof(lc_abi)),
                            LC_ABI_MAJOR, LC_ABI_MINOR, LC_ABI_LAYOUT_REVISION,
                            0};

/// `kLinkcellThreadsEnv`, when it holds an integer, is `lc_set_threads`.
/// A blank value leaves the library's width. Anything else refuses it.
std::string applyLinkcellThreads(const dynlib::Handle &handle) {
  std::string why;
  const std::optional<int> width =
      detail::parseLinkcellThreads(std::getenv(kLinkcellThreadsEnv), why);
  if (!why.empty()) {
    return why;
  }
  if (!width) {
    return {};
  }
  using SetFn = void (*)(int);
  const auto set = dynlib::loadSym<SetFn>(handle, "lc_set_threads");
  if (set == nullptr) {
    return std::string(kLinkcellThreadsEnv) +
           " is set and the library has no lc_set_threads";
  }
  set(*width);
  return {};
}

/// Loads one candidate. Returns an empty string and fills `out`, or the
/// reason the candidate cannot be used; the library is then closed.
std::string tryLoad(const std::string &path, Loaded &out) {
  const dynlib::Handle handle = dynlib::open(path.c_str());
  if (!handle) {
    const std::string why = dynlib::error();
    return why.empty() ? std::string("cannot be loaded") : why;
  }
  auto refuse = [&](std::string why) {
    dynlib::close(handle);
    return why;
  };
  // The stamp first: nothing else is taken from a library that does not
  // serve the header this file was compiled against.
  using StampFn = std::int32_t (*)(lc_abi *);
  using CompatibleFn = std::int32_t (*)(const lc_abi *);
  using OpsFn = std::int32_t (*)(lc_row_ops *);
  using VersionFn = const char *(*)(void);
  const auto abi_stamp = dynlib::loadSym<StampFn>(handle, "lc_abi_stamp");
  const auto abi_compatible =
      dynlib::loadSym<CompatibleFn>(handle, "lc_abi_compatible");
  if (abi_stamp == nullptr || abi_compatible == nullptr) {
    return refuse("has no lc_abi_stamp or lc_abi_compatible (a linkcell "
                  "without an ABI stamp)");
  }
  // Compatibility is the same major and the same layout revision. The
  // minor is reported and not compared: what the library has is read
  // from the table and the capabilities below.
  lc_abi abi;
  std::memset(&abi, 0, sizeof abi);
  abi.size = static_cast<std::uint32_t>(sizeof abi);
  if (abi_stamp(&abi) != LC_STATUS_OK) {
    return refuse("wrote no ABI stamp");
  }
  if (abi_compatible(&kHeaderAbi) != 1) {
    return refuse("serves ABI " + stamp(abi) +
                  ", and rgpot was compiled against " + stamp(kHeaderAbi));
  }
  const auto ops_get = dynlib::loadSym<OpsFn>(handle, "lc_row_ops_get");
  if (ops_get == nullptr) {
    return refuse("has no lc_row_ops_get");
  }
  lc_row_ops ops;
  std::memset(&ops, 0, sizeof ops);
  ops.size = static_cast<std::uint32_t>(sizeof ops);
  if (ops_get(&ops) != LC_STATUS_OK) {
    return refuse("lc_row_ops_get failed");
  }
  // A null member is an operation the library does not have.
  const char *missing = ops.build_request == nullptr  ? "build_request"
                        : ops.free == nullptr         ? "free"
                        : ops.rows == nullptr         ? "rows"
                        : ops.info == nullptr         ? "info"
                        : ops.bound == nullptr        ? "bound"
                        : ops.last_error == nullptr   ? "last_error"
                        : ops.capabilities == nullptr ? "capabilities"
                                                      : nullptr;
  if (missing != nullptr) {
    return refuse(std::string("lacks the row-grid operation ") + missing);
  }
  lc_caps caps;
  std::memset(&caps, 0, sizeof caps);
  caps.size = static_cast<std::uint32_t>(sizeof caps);
  if (ops.capabilities(&caps) != LC_STATUS_OK) {
    return refuse("the capabilities operation failed");
  }
  // The request rgpot writes sets fields up to excludeSelfImages, the
  // sixteenth; a library that knows fewer would ignore some of them.
  const char *absent = caps.open_axes != 1         ? "open_axes"
                       : caps.closed_periodic != 1 ? "closed_periodic"
                       : caps.request_fields < 16  ? "request_fields >= 16"
                                                   : nullptr;
  if (absent != nullptr) {
    return refuse(std::string("lacks the capability ") + absent);
  }
  if (const std::string why = applyLinkcellThreads(handle); !why.empty()) {
    return refuse(why);
  }
  out.handle = handle;
  out.ops = ops;
  out.abi = abi;
  out.path = path;
  if (const auto version = dynlib::loadSym<VersionFn>(handle, "lc_version");
      version != nullptr) {
    out.version = version();
  }
  return {};
}

std::string report(const Loaded &library) {
  return "abi library=linkcell header=" + stamp(kHeaderAbi) +
         " loaded=" + stamp(library.abi) + " version=" +
         (library.version.empty() ? std::string("unknown") : library.version) +
         " path=" + library.path + " status=verified";
}

/// The loaded library, loading it on the first call. The caller holds
/// the mutex.
const Loaded &loadLocked(State &shared) {
  if (shared.loaded) {
    return shared.library;
  }
  const std::vector<Candidate> list = candidates(shared.explicit_path);
  std::string tried;
  for (const Candidate &candidate : list) {
    Loaded library;
    const std::string why = tryLoad(candidate.path, library);
    if (why.empty()) {
      shared.library = library;
      shared.loaded = true;
      if (const char *say = std::getenv("RGPOT_LINKCELL_REPORT");
          say != nullptr && say[0] != '\0') {
        std::fprintf(stderr, "%s\n", report(shared.library).c_str());
      }
      return shared.library;
    }
    tried += "\n  " + candidate.source + ": " + candidate.path + ": " + why;
  }
  if (list.empty()) {
    tried = "\n  no candidate: no path was set and the directory of librgpot "
            "is not known";
  }
  throw std::runtime_error(std::string("rgpot: the neighbour search needs the "
                                       "linkcell library and none could be "
                                       "used. Searched, in order:") +
                           tried + "\nSet " + kLinkcellLibraryEnv +
                           " to the path of liblinkcell, call "
                           "rgpot::nlist::setLinkcellLibrary, or install "
                           "liblinkcell beside librgpot.");
}

} // namespace

void setLinkcellLibrary(const std::string &path) {
  State &shared = state();
  const std::lock_guard<std::mutex> lock(shared.mutex);
  if (shared.loaded) {
    throw std::logic_error("rgpot: a linkcell library is already loaded from " +
                           shared.library.path);
  }
  shared.explicit_path = path;
}

std::string linkcellStatus() {
  State &shared = state();
  const std::lock_guard<std::mutex> lock(shared.mutex);
  return report(loadLocked(shared));
}

bool linkcellLoaded() noexcept {
  State &shared = state();
  const std::lock_guard<std::mutex> lock(shared.mutex);
  return shared.loaded;
}

namespace detail {

const lc_row_ops &linkcellOps() {
  State &shared = state();
  const std::lock_guard<std::mutex> lock(shared.mutex);
  return loadLocked(shared).ops;
}

std::string linkcellError(const lc_row_ops &ops) {
  const char *message = ops.last_error();
  return message != nullptr ? std::string(message)
                            : std::string("the call failed");
}

namespace {

/// One `NeighborRequest` message of the shared potential schema, in the
/// standard stream framing, as 64-bit words.
///
/// The struct has six data words and three pointers: `cutoff` and `skin`
/// in words 0 and 1; `format`, `cut`, the four booleans and `mode` in
/// bytes 16 to 19, `limit` in bytes 20 to 23; `cursor` in word 3; `shell`
/// in bytes 32 and 33; `binEdge` in word 5; then the pointers `periodic`,
/// `systems` and `origin`. A boolean or `mode` is stored as its value
/// XOR its default, so zero bits mean the defaults. One `NeighborSystem`
/// has a data word, `count`, and one pointer, `box`.
std::array<std::uint64_t, 24>
neighborRequest(double radius, const bool periodic[3], const double lattice[9],
                std::size_t n, bool exclude_self_images) {
  static_assert(
      std::endian::native == std::endian::little,
      "the request is written word by word, which is the wire order on a "
      "little-endian host only");
  constexpr std::uint64_t kCutLoose = 1;  // neighborCutLoose
  constexpr std::uint64_t kShellFull = 1; // NeighborShell.full
  auto list = [](std::uint64_t offset, std::uint64_t size_code,
                 std::uint64_t count) {
    return (offset << 2) | 1u | (((count << 3) | size_code) << 32);
  };
  std::array<std::uint64_t, 24> w{};
  // Segment table: one segment of 23 words.
  w[0] = std::uint64_t{23} << 32;
  std::uint64_t *m = w.data() + 1;
  // Root pointer: a struct right after it, six data words, three pointers.
  m[0] = (std::uint64_t{6} << 32) | (std::uint64_t{3} << 48);
  // cutoff: the radius. A loose cut with no skin keeps dist2 <= cutoff^2.
  m[1] = std::bit_cast<std::uint64_t>(radius);
  m[2] = 0; // skin
  m[3] = (kCutLoose << 8) |
         (std::uint64_t{exclude_self_images ? 1u : 0u} << (16 + 3));
  m[4] = 0; // cursor
  m[5] = kShellFull;
  m[6] = 0; // binEdge: the builder's
  // periodic: three bits, in word 10.
  m[7] = list(2, 1, 3);
  // systems: one struct of two words behind a tag, in words 11 to 13.
  m[8] = list(2, 7, 2);
  m[9] = 0; // origin: the cell starts at zero
  m[10] = (periodic[0] ? 1u : 0u) | (periodic[1] ? 2u : 0u) |
          (periodic[2] ? 4u : 0u);
  m[11] = (std::uint64_t{1} << 2) | (std::uint64_t{1} << 32) |
          (std::uint64_t{1} << 48);
  m[12] = static_cast<std::uint32_t>(n);
  // box: nine doubles right after this pointer.
  m[13] = list(0, 5, 9);
  for (int k = 0; k < 9; ++k) {
    m[14 + k] = std::bit_cast<std::uint64_t>(lattice[k]);
  }
  return w;
}

/// A force that runs while this thread is exiting.
///
/// macOS destroys the Rust thread-locals inside linkcell before C++
/// thread_local objects. The build then panics in LocalKey::with. The
/// library catches that panic and returns LC_STATUS_INTERNAL, and
/// lc_last_error returns null, so a throw from the caller would escape
/// a destructor and abort the process. The bool has no destructor and
/// stays readable through the rest of thread exit. The arm is
/// registered on the first grid, after a kept potential created
/// earlier, so the arm runs first and the potential's destructor sees
/// the flag. MinGW can free its emulated TLS block before those
/// destructors, which is the fault ThreadLocal.hpp avoids, so the arm
/// stays off there. Apple already retires the thread through
/// `retireLinkcellThread` and the pthread key, so the arm stays off there too.
struct ThreadExit {
  static bool &dying() noexcept {
    thread_local bool dead = false;
    return dead;
  }

  struct Arm {
    ~Arm() { dying() = true; }
  };

  static void arm() noexcept {
    (void)dying();
    thread_local Arm armed;
    (void)armed;
  }
};

bool linkcellThreadExiting() noexcept {
#if !defined(__MINGW32__) && !defined(__APPLE__)
  if (ThreadExit::dying()) {
    return true;
  }
  ThreadExit::arm();
#endif
  return false;
}

} // namespace

void retireLinkcellThread() noexcept {
#if defined(__APPLE__)
  g_linkcell_exiting = true;
  detail::setImageLibraryRetireHook(
      []() noexcept { return g_linkcell_exiting; });
#endif
}

#if defined(__APPLE__)
namespace {
struct ArmImageRetireHook {
  ArmImageRetireHook() noexcept {
    detail::setImageLibraryRetireHook(
        []() noexcept { return g_linkcell_exiting; });
  }
};
const ArmImageRetireHook arm_image_retire_hook{};
} // namespace
#endif

namespace {

/// linkcell cuts every axis into bins no wider than the narrowest face
/// spacing and keeps a record of each bin within the radius, so one thin
/// axis makes all three counts large. Past this many records the grid takes
/// longer to set up than a walk of every pair, and soon more memory than a
/// machine has.
constexpr double kMaxGridReach = 1 << 22;

bool tooThin(const double *box, const bool periodic[3], double search) {
  double narrowest = std::numeric_limits<double>::infinity();
  for (int axis = 0; axis < 3; ++axis) {
    const double spacing = nlist::faceSpacing(box, axis);
    if (periodic[axis] && spacing > 0.0) {
      narrowest = std::min(narrowest, spacing);
    }
  }
  const double span = 2.0 * std::ceil(search / narrowest) + 1.0;
  return span * span * span > kMaxGridReach;
}

} // namespace

BuiltGrid buildGrid(const double *xyz, std::size_t n, const double *box9,
                    const bool periodic[3], double search,
                    bool exclude_self_images) {
#if defined(__APPLE__)
  if (g_linkcell_exiting) {
    BuiltGrid skipped;
    skipped.cannot_bin = true;
    return skipped;
  }
#endif
  BuiltGrid built;
  built.ops = &linkcellOps();
#if defined(__APPLE__)
  arm_linkcell_exit_key();
#endif
  const lc_row_ops &ops = *built.ops;
  if (n > static_cast<std::size_t>(std::numeric_limits<std::int32_t>::max()) ||
      tooThin(box9, periodic, search)) {
    built.cannot_bin = true;
    return built;
  }
  if (linkcellThreadExiting()) {
    built.cannot_bin = true;
    return built;
  }
  // linkcell accepts a cell whose determinant is between 1e-18 and the
  // largest double, in the cube of its unit. A search radius far from
  // one is brought there by a power of two, which changes no rounding.
  int exponent = 0;
  (void)std::frexp(search, &exponent);
  const double scale =
      exponent > 9 || exponent < -9 ? std::ldexp(1.0, -exponent) : 1.0;
  double lattice[9];
  double edges = 0.0;
  for (int a = 0; a < 3; ++a) {
    double length2 = 0.0;
    for (int c = 0; c < 3; ++c) {
      lattice[3 * a + c] = box9[3 * a + c] * scale;
      length2 += lattice[3 * a + c] * lattice[3 * a + c];
    }
    edges += std::sqrt(length2);
  }
  // linkcell takes a cell whose other entries are below 1e-12 of the sum of
  // its face widths, and below 1e-12 of one length unit when that sum is less
  // than one, as diagonal, drops those entries, and takes the edges as
  // positive lengths. A vector and its negative span the same lattice, so a
  // vector is handed over with a positive edge, and its shifts get their sign
  // back.
  double tilt = 0.0;
  double longest = 0.0;
  double shortest = std::numeric_limits<double>::infinity();
  for (int k = 0; k < 9; ++k) {
    const double size = std::abs(lattice[k]);
    if (k % 4 == 0) {
      longest = std::max(longest, size);
      if (periodic[k / 4]) {
        shortest = std::min(shortest, size);
      }
    } else {
      tilt = std::max(tilt, size);
    }
  }
  const bool diagonal = tilt <= 4.0e-12 * std::max(longest, 1.0);
  if (diagonal) {
    for (int a = 0; a < 3; ++a) {
      built.flipped[a] = lattice[4 * a] < 0.0;
      if (built.flipped[a]) {
        for (int c = 0; c < 3; ++c) {
          lattice[3 * a + c] = -lattice[3 * a + c];
        }
      }
    }
  }
  std::vector<double> scaled;
  const double *points = xyz;
  if (scale != 1.0) {
    scaled.resize(3 * n);
    for (std::size_t k = 0; k < 3 * n; ++k) {
      scaled[k] = xyz[k] * scale;
    }
    points = scaled.data();
  }
  double reach = 0.0;
  for (std::size_t k = 0; k < 3 * n; ++k) {
    reach = std::max(reach, std::abs(points[k]));
  }
  // The grid measures a pair from coordinates it folded into the cell,
  // and the caller measures it from the coordinates as given. The two can
  // differ in the last bits, more for an atom far outside the cell, and a
  // lattice can have a whole shell of pairs exactly at the radius. The
  // radius is widened by more than that difference. This decides nothing:
  // the caller keeps a pair by its own distance against its own radius.
  // linkcell reads the radius before the cell, and refuses one whose square
  // overflows. The slack stops short of that, so that a cell or an atom
  // out of range is what the message names, and not the cutoff.
  constexpr double kLargestSlack = 1e150;
  double radius = search * scale;
  double slack = std::min(kLargestSlack, 64.0 *
                                             std::numeric_limits<double>::epsilon() *
                                             (reach + edges + radius));
  // Below the radius by twice that difference, the two agree on the pair.
  // Any other image is at least a face spacing away from this one, so it
  // is further than this one, and outside the widened radius.
  const double sure = radius - 2.0 * slack;
  bool one_image = sure > 0.0;
  for (int a = 0; a < 3; ++a) {
    // The spacing of a sheared cell carries its own rounding.
    one_image = one_image &&
                (!periodic[a] || faceSpacing(lattice, a) >= (2.0 + 1e-9) * radius);
  }
  if (one_image) {
    built.sure2 = sure * sure;
  }
  if (diagonal && tilt > 0.0) {
    // An image is off by the dropped entries once for each step to it.
    slack += 4.0 * tilt * ((radius + slack + 2.0 * reach) / shortest + 1.0);
  }
  radius += std::min(kLargestSlack, slack);
  const auto request =
      neighborRequest(radius, periodic, lattice, n, exclude_self_images);
  lc_row_request args;
  std::memset(&args, 0, sizeof args);
  args.size = static_cast<std::uint32_t>(sizeof args);
  args.xyz = points;
  args.n = n;
  args.request = reinterpret_cast<const std::uint8_t *>(request.data());
  args.request_len = request.size() * sizeof(std::uint64_t);
  // The status decides. The message is only what a person reads.
  const std::int32_t status = ops.build_request(&args, nullptr, &built.handle);
  if (status == LC_STATUS_OK) {
    return built;
  }
  built.handle = nullptr;
  if (status == LC_STATUS_TOO_MANY_CELLS || status == LC_STATUS_OVERFLOW ||
      (status == LC_STATUS_INTERNAL && ops.last_error() == nullptr)) {
    // An internal failure with no message is the same exit: the
    // thread-local slot was already gone, so the geometry was not
    // refused. Walk every pair.
    built.cannot_bin = true;
    return built;
  }
  throw std::invalid_argument("linkcell: " + linkcellError(ops));
}

namespace {

/// Shifts that can meet the cutoff on one axis. A non-periodic axis has
/// none. The caller has already refused a shell count past the cap, so a
/// non-positive spacing here contributes no shift.
int shiftExtent(bool periodic, double cutoff, double spacing) noexcept {
  if (!periodic || !(cutoff > 0.0) || !std::isfinite(cutoff) ||
      !(spacing > 0.0) || !std::isfinite(spacing)) {
    return 0;
  }
  const double shells = std::ceil(cutoff / spacing);
  if (!(shells >= 0.0) || !std::isfinite(shells)) {
    return 0;
  }
  constexpr double kCap = 1024.0;
  if (shells > kCap) {
    return static_cast<int>(kCap);
  }
  return static_cast<int>(shells);
}

} // namespace
} // namespace detail

namespace {

/// The image of a row in the caller's cell.
void toCaller(const ReducedCell &cell, ImageRow &row) {
  if (!cell.callerShift(row.h, row.k, row.l)) {
    throw std::invalid_argument(
        "image walk: an image index of the slanted cell exceeds the range of "
        "an int; write the cell with shorter vectors");
  }
}

/// The order of a scan over the pairs and over the shifts.
bool scanOrder(const ImageRow &a, const ImageRow &b) {
  return std::array<int, 5>{a.i, a.j, a.h, a.k, a.l} <
         std::array<int, 5>{b.i, b.j, b.h, b.k, b.l};
}

} // namespace

struct HalfImageWalk::State {
  detail::BuiltGrid built;
  /// The cell the walk searches. Shifts leave it as those of the caller's.
  ReducedCell cell;
  std::size_t n = 0;
  /// The grid cannot bin this cell. `next` enumerates every pair.
  bool direct = false;
  int extent[3]{};
  /// Fractional coordinates on the periodic axes. The window of a pair is
  /// centred on its nearest lattice shift, so an atom given outside the
  /// cell still meets every image inside the cutoff.
  std::vector<double> frac;
  int lo[3]{};
  int hi[3]{};
  /// The atom `next` reads from, in both walks.
  std::size_t scan_i = 0;
  std::size_t scan_j = 0;
  int scan_h = 0;
  int scan_k = 0;
  int scan_l = 0;

  void openPair() noexcept {
    for (int axis = 0; axis < 3; ++axis) {
      int centre = 0;
      if (scan_i != scan_j && extent[axis] > 0) {
        centre = static_cast<int>(
            std::llround(frac[3 * scan_i + axis] - frac[3 * scan_j + axis]));
      }
      lo[axis] = centre - extent[axis];
      hi[axis] = centre + extent[axis];
    }
    scan_h = lo[0];
    scan_k = lo[1];
    scan_l = lo[2];
  }

  ~State() {
    if (built.handle != nullptr) {
      built.ops->free(built.handle);
    }
  }
};

HalfImageWalk::HalfImageWalk(const double *pos, std::size_t n,
                             const double *box,
                             const std::array<bool, 3> &periodic, double cutoff)
    : state_(std::make_unique<State>()) {
  const bool axes[3] = {periodic[0], periodic[1], periodic[2]};
  state_->n = n;
  state_->cell = reduceCell(box, periodic);
  const ReducedCell &cell = state_->cell;
  if (cell.refused) {
    throw std::invalid_argument(std::string("image walk: ") + kRefusedCell);
  }
  double search = cutoff;
  if (cell.changed) {
    // The caller measures an image with its own vectors, whose multiples
    // round by more than those of the short ones do.
    double low[3] = {0.0, 0.0, 0.0};
    double high[3] = {0.0, 0.0, 0.0};
    for (std::size_t a = 0; a < n; ++a) {
      for (std::size_t axis = 0; axis < 3; ++axis) {
        const double f = cell.inverse[axis] * (pos[3 * a] - pos[0]) +
                         cell.inverse[3 + axis] * (pos[3 * a + 1] - pos[1]) +
                         cell.inverse[6 + axis] * (pos[3 * a + 2] - pos[2]);
        low[axis] = std::min(low[axis], f);
        high[axis] = std::max(high[axis], f);
      }
    }
    for (std::size_t axis = 0; axis < 3; ++axis) {
      if (periodic[axis]) {
        const double images =
            cutoff / cell.height[axis] + (high[axis] - low[axis]) + 1.0;
        search += 4.0 * images * cell.rounding[axis];
      }
    }
  }
  const double *walked = cell.changed ? cell.box.data() : box;
  state_->built = detail::buildGrid(pos, n, walked, axes, search, false);
  if (state_->built.cannot_bin) {
    // The neighbour list walks this geometry as one bin. The image sum
    // does the same: every pair, and every shift the cutoff can reach.
    // A retired neighbour library on this thread is the same answer, and
    // calling it then would use locals that are already gone.
    if (n >
        static_cast<std::size_t>(std::numeric_limits<std::int32_t>::max())) {
      throw std::invalid_argument("image walk: the cell is too long for its "
                                  "bins, or the atoms too far apart");
    }
    state_->direct = true;
    for (int axis = 0; axis < 3; ++axis) {
      state_->extent[axis] =
          detail::shiftExtent(periodic[static_cast<std::size_t>(axis)], search,
                              nlist::faceSpacing(walked, axis));
    }
    state_->frac.assign(3 * n, 0.0);
    if (state_->extent[0] > 0 || state_->extent[1] > 0 ||
        state_->extent[2] > 0) {
      double inverse[9];
      if (!detail::invertColumns(walked, inverse)) {
        throw std::invalid_argument("image walk: periodic cell is singular");
      }
      for (int axis = 0; axis < 3; ++axis) {
        if (state_->extent[axis] == 0) {
          continue;
        }
        double low = 0.0;
        double high = 0.0;
        for (std::size_t a = 0; a < n; ++a) {
          const double f = inverse[axis] * pos[3 * a] +
                           inverse[3 + axis] * pos[3 * a + 1] +
                           inverse[6 + axis] * pos[3 * a + 2];
          if (!std::isfinite(f)) {
            throw std::invalid_argument(
                "image walk: non-finite fractional coordinate");
          }
          state_->frac[3 * a + static_cast<std::size_t>(axis)] = f;
          low = a == 0 ? f : std::min(low, f);
          high = a == 0 ? f : std::max(high, f);
        }
        // Every centre and its window must stay an `int`.
        const double room =
            static_cast<double>(std::numeric_limits<int>::max()) - 1.0 -
            static_cast<double>(state_->extent[axis]);
        if (!(high - low < room)) {
          throw std::invalid_argument(
              "image walk: fractional separation exceeds lattice index range");
        }
      }
    }
    state_->scan_i = 0;
    state_->scan_j = 0;
    state_->openPair();
  }
}

HalfImageWalk::~HalfImageWalk() = default;

bool HalfImageWalk::binned() const noexcept { return !state_->direct; }

bool HalfImageWalk::next(std::vector<ImageRow> &rows) {
  rows.clear();
  State &state = *state_;
  if (state.direct) {
    if (state.scan_i >= state.n) {
      return false;
    }
    constexpr std::size_t kBlock = 4096;
    auto advance = [&]() {
      if (state.scan_l < state.hi[2]) {
        ++state.scan_l;
        return true;
      }
      state.scan_l = state.lo[2];
      if (state.scan_k < state.hi[1]) {
        ++state.scan_k;
        return true;
      }
      state.scan_k = state.lo[1];
      if (state.scan_h < state.hi[0]) {
        ++state.scan_h;
        return true;
      }
      if (state.scan_j + 1 < state.n) {
        ++state.scan_j;
        state.openPair();
        return true;
      }
      ++state.scan_i;
      if (state.scan_i >= state.n) {
        return false;
      }
      state.scan_j = state.scan_i;
      state.openPair();
      return true;
    };
    // The shifts of a slanted cell come in the order of its short vectors
    // and are sorted below, so a pair is not split over two blocks.
    auto open = [&]() {
      return state.cell.changed &&
             (state.scan_h != state.lo[0] || state.scan_k != state.lo[1] ||
              state.scan_l != state.lo[2]);
    };
    while (state.scan_i < state.n && (rows.size() < kBlock || open())) {
      const bool self = state.scan_i == state.scan_j;
      ImageRow row{static_cast<std::int32_t>(state.scan_i),
                   static_cast<std::int32_t>(state.scan_j), state.scan_h,
                   state.scan_k, state.scan_l};
      toCaller(state.cell, row);
      if (!self || detail::keepSelfShift(row.h, row.k, row.l)) {
        rows.push_back(row);
      }
      if (!advance()) {
        break;
      }
    }
    if (state.cell.changed) {
      std::sort(rows.begin(), rows.end(), scanOrder);
    }
    return !rows.empty();
  }
  if (state.scan_i >= state.n) {
    return false;
  }
  // The library hands over one entry at a time. A buffered read would walk
  // a row again from its start for every buffer the row does not fit in,
  // and a row of a wide cutoff holds thousands of images.
  struct Reader {
    std::vector<ImageRow> &rows;
    const detail::BuiltGrid &built;
    const ReducedCell &cell;
    std::size_t row_begin;
    std::int32_t open;
    std::exception_ptr failure;

    /// The open row is complete: put it in the order of a scan over j and
    /// over the shift.
    void close() {
      std::sort(rows.begin() + static_cast<std::ptrdiff_t>(row_begin),
                rows.end(), scanOrder);
      row_begin = rows.size();
    }

    /// False when the block is full, with `open` the row to read next.
    bool take(const lc_row &read) {
      constexpr std::size_t kBlock = 4096;
      if (read.i != open) {
        close();
        open = read.i;
        if (rows.size() >= kBlock) {
          return false;
        }
      }
      ImageRow row{read.i, read.j, read.shift[0], read.shift[1], read.shift[2]};
      // A shift along a vector handed over by its length has the other
      // sign in the cell as given.
      if (built.flipped[0]) {
        row.h = -row.h;
      }
      if (built.flipped[1]) {
        row.k = -row.k;
      }
      if (built.flipped[2]) {
        row.l = -row.l;
      }
      toCaller(cell, row);
      // The library's half list keeps one of the two signs of a self image.
      // This list keeps the positive one, the same image seen from the
      // other side.
      if (row.i == row.j && !detail::keepSelfShift(row.h, row.k, row.l)) {
        row.h = -row.h;
        row.k = -row.k;
        row.l = -row.l;
      }
      rows.push_back(row);
      return true;
    }
  } reader{rows,
           state.built,
           state.cell,
           0,
           static_cast<std::int32_t>(state.scan_i),
           nullptr};
  const lc_row_ops &ops = *state.built.ops;
  const std::int32_t status = ops.rows(
      state.built.handle, state.scan_i, state.n, 1,
      [](void *user, const lc_row *read) -> std::int32_t {
        auto &target = *static_cast<Reader *>(user);
        // An exception must not cross the library.
        try {
          return target.take(*read) ? 0 : 1;
        } catch (...) {
          target.failure = std::current_exception();
          return 1;
        }
      },
      &reader);
  if (reader.failure) {
    std::rethrow_exception(reader.failure);
  }
  if (status == LC_STATUS_STOPPED) {
    state.scan_i = static_cast<std::size_t>(reader.open);
    return true;
  }
  if (status != LC_STATUS_OK) {
    throw std::runtime_error("linkcell: " + detail::linkcellError(ops));
  }
  reader.close();
  state.scan_i = state.n;
  return !rows.empty();
}

} // namespace rgpot::nlist
