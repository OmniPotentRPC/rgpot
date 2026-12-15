The mingw-w64 wine tests that link libgomp statically join every libgomp
worker before the test program returns.
A shrinking team releases its extra threads without waiting.
ExitProcess can end one of them while it still holds the winpthreads
thread-list mutex, and the destructor of libgomp-1.dll then does not
return.
The C++ unit tests, the Fortran gather tests, the nlist programs,
meam_c_entry, the plugin tests, lj_eval and the pot-spec tests link it
that way.
test_engine, test_external_potentials and the C++ layout test keep their
existing link.
Each loads a DLL that imports libgomp-1.dll, so a static libgomp in the
executable would be a second runtime, and the linker wrap of
pthread_detach cannot reach the call inside that DLL.
Programs that load librgpot are unchanged.
Library behaviour is unchanged.
