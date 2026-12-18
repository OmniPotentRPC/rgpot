The MinGW thread-local header declares thread atexit itself.
When _GLIBCXX_NOTHROW is defined the declaration uses it, and
otherwise it uses noexcept. thread_local_nothrow_check is a static
library that compiles that noexcept declaration.
The layout tests keep their abi alias.
