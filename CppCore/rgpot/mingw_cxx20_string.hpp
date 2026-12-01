#pragma once

// libstdc++ declares extern template class basic_string only through
// C++17, so a C++20 unit can emit ~basic_string and _M_create. A
// default link of that unit succeeds. Linking it with
// -Wl,--whole-archive -lstdc++ reports multiple definitions of those
// members, because the import library defines them too. Declaring the
// class extern template again selects the import library. <string> is
// parsed with inlining disabled, so the destructor and the allocating
// members are calls into that copy and are not emitted here.
//
// The import library's C++17 instantiation has no starts_with or
// ends_with. The definitions below emit those members in this unit.
// Cxx20StringGuard.cc is compiled without this header and declares the
// same members extern template, so the link needs these definitions.
// RGPOT_MINGW_CXX20_STRING is defined only when they are emitted.
//
// extern template class does not cover a member template. A translation
// unit that builds a string from two char pointers can still emit
// basic_string(char const*, char const*, allocator const&).
//
// _args is shared with C targets, so this header has to be valid C.

#ifdef __cplusplus
#if defined(__MINGW32__) && __cplusplus > 201703L
#pragma GCC push_options
#pragma GCC optimize("no-inline")
#endif
#include <string>
#if defined(__MINGW32__) && __cplusplus > 201703L
#pragma GCC pop_options
extern template class std::basic_string<char>;
extern template class std::basic_string<wchar_t>;
#define RGPOT_MINGW_CXX20_STRING 1
template bool std::basic_string<char>::starts_with(
    std::basic_string_view<char>) const;
template bool std::basic_string<char>::starts_with(char) const;
template bool std::basic_string<char>::starts_with(char const *) const;
template bool std::basic_string<char>::ends_with(
    std::basic_string_view<char>) const;
template bool std::basic_string<char>::ends_with(char) const;
template bool std::basic_string<char>::ends_with(char const *) const;

template bool std::basic_string<wchar_t>::starts_with(
    std::basic_string_view<wchar_t>) const;
template bool std::basic_string<wchar_t>::starts_with(wchar_t) const;
template bool std::basic_string<wchar_t>::starts_with(wchar_t const *) const;
template bool std::basic_string<wchar_t>::ends_with(
    std::basic_string_view<wchar_t>) const;
template bool std::basic_string<wchar_t>::ends_with(wchar_t) const;
template bool std::basic_string<wchar_t>::ends_with(wchar_t const *) const;
#endif
#endif
