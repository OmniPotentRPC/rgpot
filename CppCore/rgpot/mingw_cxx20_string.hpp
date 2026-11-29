#pragma once

// libstdc++ declares `extern template class basic_string<char>` only
// through C++17. A C++20 translation unit therefore emits its own copy
// of members such as reserve and _M_assign. That declaration does not
// cover member templates, so `_M_construct<char const*>` is still
// emitted, and a whole-archive link of the import library defines it
// again. The declarations below select the import library's copies of
// the ordinary members and of the `_M_construct` specializations it
// exports. It is force-included for MinGW C++ only.

// _args is shared with C targets, so this header has to be valid C.
#ifdef __cplusplus
#include <string>
#if defined(__MINGW32__) && __cplusplus > 201703L
extern template class std::basic_string<char>;
extern template class std::basic_string<wchar_t>;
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
