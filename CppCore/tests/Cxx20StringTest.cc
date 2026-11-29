// MIT License
// Copyright 2023--present rgpot developers

// MinGW force-includes mingw_cxx20_string.hpp. That header emits
// starts_with and ends_with and leaves the other string members in
// the import library. Cxx20StringGuard.cc calls the two members and
// does not instantiate them, so this test fails to link when the
// header or those definitions are absent.

#if defined(__MINGW32__)
#ifndef RGPOT_MINGW_CXX20_STRING
#error the MinGW C++20 string header was not force-included
#endif
#endif

#include <string>

#include <catch2/catch_all.hpp>

#if defined(__MINGW32__)
#include <atomic>
#include <cstdlib>
#include <new>

bool rgpot_cxx20_string_members();

namespace {

std::atomic<long> live_allocations{0};
std::atomic<long> allocation_count{0};

std::string returned_text() {
  std::string text(64, 'x');
  return text.empty() ? std::string("dlopen failed") : text;
}

} // namespace

void *operator new(std::size_t size) {
  void *p = std::malloc(size == 0 ? 1 : size);
  if (p == nullptr) {
    throw std::bad_alloc();
  }
  live_allocations.fetch_add(1, std::memory_order_relaxed);
  allocation_count.fetch_add(1, std::memory_order_relaxed);
  return p;
}

void operator delete(void *p) noexcept {
  if (p != nullptr) {
    live_allocations.fetch_sub(1, std::memory_order_relaxed);
    std::free(p);
  }
}

void operator delete(void *p, std::size_t) noexcept { operator delete(p); }

TEST_CASE("A returned string is allocated with the import library") {
  REQUIRE(rgpot_cxx20_string_members());
  {
    const std::string warm = returned_text();
    REQUIRE(warm.size() == 64);
  }
  const long before_live = live_allocations.load();
  const long before_count = allocation_count.load();
  bool sized = false;
  {
    const std::string got = returned_text();
    sized = got.size() == 64;
  }
  REQUIRE(sized);
  REQUIRE(allocation_count.load() == before_count);
  REQUIRE(live_allocations.load() == before_live);
}
#else
TEST_CASE("C++20 string prefix and suffix link") {
  const std::string text("abc");
  REQUIRE(text.starts_with("ab"));
  REQUIRE(text.starts_with('a'));
  REQUIRE(text.ends_with("bc"));
  REQUIRE(text.ends_with('c'));
}
#endif
