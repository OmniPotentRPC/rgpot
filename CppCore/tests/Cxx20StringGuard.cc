// MIT License
// Copyright 2023--present rgpot developers

// Compiled without mingw_cxx20_string.hpp. The class stays in the
// import library, so this unit does not emit a destructor. The member
// declarations suppress the implicit instantiations of starts_with and
// ends_with. The link needs the definitions the force-included header
// emits. A build that drops the header, or those definitions, does not
// link.

#pragma GCC push_options
#pragma GCC optimize("no-inline")
#include <string>
#pragma GCC pop_options

extern template class std::basic_string<char>;
extern template class std::basic_string<wchar_t>;

extern template bool std::basic_string<char>::starts_with(
    std::basic_string_view<char>) const;
extern template bool std::basic_string<char>::starts_with(char) const;
extern template bool std::basic_string<char>::starts_with(char const *) const;
extern template bool std::basic_string<char>::ends_with(
    std::basic_string_view<char>) const;
extern template bool std::basic_string<char>::ends_with(char) const;
extern template bool std::basic_string<char>::ends_with(char const *) const;

extern template bool std::basic_string<wchar_t>::starts_with(
    std::basic_string_view<wchar_t>) const;
extern template bool std::basic_string<wchar_t>::starts_with(wchar_t) const;
extern template bool std::basic_string<wchar_t>::starts_with(
    wchar_t const *) const;
extern template bool std::basic_string<wchar_t>::ends_with(
    std::basic_string_view<wchar_t>) const;
extern template bool std::basic_string<wchar_t>::ends_with(wchar_t) const;
extern template bool std::basic_string<wchar_t>::ends_with(
    wchar_t const *) const;

bool rgpot_cxx20_string_members() {
  const std::string text("abc");
  const std::wstring wide(L"abc");
  return text.starts_with(std::string_view("ab")) && text.starts_with('a') &&
         text.starts_with("ab") && text.ends_with(std::string_view("bc")) &&
         text.ends_with('c') && text.ends_with("bc") &&
         wide.starts_with(std::wstring_view(L"ab")) && wide.starts_with(L'a') &&
         wide.starts_with(L"ab") && wide.ends_with(std::wstring_view(L"bc")) &&
         wide.ends_with(L'c') && wide.ends_with(L"bc");
}
