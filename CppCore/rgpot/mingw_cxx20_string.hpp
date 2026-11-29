#pragma once

// libstdc++ declares extern template class basic_string only through
// C++17. A C++20 translation unit therefore emits its own copy of
// members such as reserve and _M_assign, and a whole-archive link of
// the import library defines those members again. The class declaration
// below selects the import library's ordinary members.
//
// That class declaration must not be the whole story. The library's
// C++20 note says its explicit instantiation has no starts_with or
// ends_with, so it omits extern template class in C++20. Putting the
// class declaration back leaves those calls undefined. The
// definitions below emit the missing members in this unit. A second
// unit can emit them too.
//
// extern template class does not cover member templates, so
// _M_construct from a pointer or a normal iterator is still emitted,
// and the same whole-archive link defines it again. Those
// specializations are declared as well.
//
// _args is shared with C targets, so this header has to be valid C.

#ifdef __cplusplus
#include <string>
#if defined(__MINGW32__) && __cplusplus > 201703L
extern template class std::basic_string<char>;
extern template class std::basic_string<wchar_t>;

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

extern template void std::basic_string<char>::_M_construct(
    char const *, char const *, std::forward_iterator_tag);
extern template void std::basic_string<char>::_M_construct(
    char *, char *, std::forward_iterator_tag);
extern template void std::basic_string<wchar_t>::_M_construct(
    wchar_t const *, wchar_t const *, std::forward_iterator_tag);
extern template void std::basic_string<wchar_t>::_M_construct(
    wchar_t *, wchar_t *, std::forward_iterator_tag);
extern template void std::basic_string<char>::_M_construct(
    __gnu_cxx::__normal_iterator<char const *, std::basic_string<char>>,
    __gnu_cxx::__normal_iterator<char const *, std::basic_string<char>>,
    std::forward_iterator_tag);
extern template void std::basic_string<char>::_M_construct(
    __gnu_cxx::__normal_iterator<char *, std::basic_string<char>>,
    __gnu_cxx::__normal_iterator<char *, std::basic_string<char>>,
    std::forward_iterator_tag);
extern template void std::basic_string<wchar_t>::_M_construct(
    __gnu_cxx::__normal_iterator<wchar_t const *, std::basic_string<wchar_t>>,
    __gnu_cxx::__normal_iterator<wchar_t const *, std::basic_string<wchar_t>>,
    std::forward_iterator_tag);
extern template void std::basic_string<wchar_t>::_M_construct(
    __gnu_cxx::__normal_iterator<wchar_t *, std::basic_string<wchar_t>>,
    __gnu_cxx::__normal_iterator<wchar_t *, std::basic_string<wchar_t>>,
    std::forward_iterator_tag);
#endif
#endif
