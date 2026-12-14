The static calculator-group probe reads its three C symbols with
dladdr on the addresses the test already links. dlsym on
RTLD_MAIN_ONLY still faults in dyld before any assertion.
