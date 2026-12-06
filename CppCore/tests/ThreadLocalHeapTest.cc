// MIT License
// Copyright 2023--present rgpot developers
//
// The MinGW helper keeps one heap object per thread and deletes it from
// the pointer __cxa_thread_atexit stored. Linux library code does not
// take that path. This test forces it.

#ifndef __MINGW32__
#define RGPOT_THREAD_LOCAL_FORCE_HEAP 1
#endif
#include "rgpot/ThreadLocal.hpp"

#include <atomic>
#include <cstdint>
#include <thread>

#include <catch2/catch_test_macros.hpp>

namespace {

struct Probe {
  Probe() { constructed.fetch_add(1); }
  ~Probe() { destroyed.fetch_add(1); }
  bool live = true;
  static std::atomic<int> constructed;
  static std::atomic<int> destroyed;
};

std::atomic<int> Probe::constructed{0};
std::atomic<int> Probe::destroyed{0};

struct Tag {};

} // namespace

TEST_CASE("heap thread local is destroyed at thread exit", "[thread-local]") {
  Probe::constructed.store(0);
  Probe::destroyed.store(0);
  Probe *seen = nullptr;
  bool same = false;
  bool live = false;
  int destroyed_inside = -1;
  std::thread first([&] {
    Probe &object = rgpot::thread_local_value<Tag, Probe>();
    Probe &again = rgpot::thread_local_value<Tag, Probe>();
    seen = &object;
    same = &again == &object;
    live = object.live;
    destroyed_inside = Probe::destroyed.load();
  });
  first.join();
  REQUIRE(same);
  REQUIRE(live);
  REQUIRE(seen != nullptr);
  REQUIRE(destroyed_inside == 0);
  REQUIRE(Probe::constructed.load() == 1);
  REQUIRE(Probe::destroyed.load() == 1);

  Probe *other = nullptr;
  std::thread second([&] {
    other = &rgpot::thread_local_value<Tag, Probe>();
  });
  second.join();
  REQUIRE(other != nullptr);
  // delete can hand the next new the same address. The counts show
  // that the first object was destroyed and a second one constructed.
  REQUIRE(Probe::constructed.load() == 2);
  REQUIRE(Probe::destroyed.load() == 2);
}

namespace {

struct Marked {
  static constexpr int live_mark = 0x4C495645;
  int mark = live_mark;
  Marked() { constructed.fetch_add(1); }
  ~Marked() {
    mark = -1;
    destroyed.fetch_add(1);
  }
  static std::atomic<int> constructed;
  static std::atomic<int> destroyed;
};

std::atomic<int> Marked::constructed{0};
std::atomic<int> Marked::destroyed{0};

struct LateTag {};

// Registered before the helper, so its destructor runs after
// destroy_thread_local. The helper pushes its registration at the
// head of the thread-atexit list.
struct LateExit {
  std::atomic<int> *mark_out = nullptr;
  std::atomic<int> *constructed_out = nullptr;
  std::atomic<std::uintptr_t> *address_out = nullptr;
  ~LateExit() {
    Marked &object = rgpot::thread_local_value<LateTag, Marked>();
    if (mark_out != nullptr) {
      mark_out->store(object.mark);
    }
    if (constructed_out != nullptr) {
      constructed_out->store(Marked::constructed.load());
    }
    if (address_out != nullptr) {
      address_out->store(reinterpret_cast<std::uintptr_t>(&object));
    }
  }
};

} // namespace

TEST_CASE("a later thread-exit destructor gets a live object",
          "[thread-local]") {
  Marked::constructed.store(0);
  Marked::destroyed.store(0);
  std::atomic<int> seen_mark{-2};
  std::atomic<int> seen_constructed{-1};
  std::atomic<std::uintptr_t> seen_address{0};
  std::thread worker([&] {
    thread_local LateExit late;
    late.mark_out = &seen_mark;
    late.constructed_out = &seen_constructed;
    late.address_out = &seen_address;
    (void)rgpot::thread_local_value<LateTag, Marked>();
  });
  worker.join();
  REQUIRE(seen_mark.load() == Marked::live_mark);
  REQUIRE(seen_constructed.load() == 2);
  REQUIRE(seen_address.load() != 0);
  REQUIRE(Marked::destroyed.load() == 2);
}
