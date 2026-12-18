The potlibc engine header compiles as C with MSVC.
Its layout checks use _Static_assert when the C dialect has that
keyword, and a char typedef when it does not.
