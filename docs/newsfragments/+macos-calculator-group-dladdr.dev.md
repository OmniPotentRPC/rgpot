The static calculator-group probe reads its three C symbols with
dladdr on the addresses the test already links. A null dladdr name
is not streamed: libc++ builds that stream with strlen. dlsym on
RTLD_MAIN_ONLY still faults in dyld before any assertion.
