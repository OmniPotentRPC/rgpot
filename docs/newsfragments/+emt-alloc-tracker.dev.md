The EMT allocation tracker test locks an atomic flag instead of a
mutex. operator delete is noexcept, and locking a destroyed mutex
throws system_error on MSYS2 winpthreads after the test has passed.
