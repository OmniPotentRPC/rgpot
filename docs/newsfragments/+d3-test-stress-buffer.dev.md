The D3 tests run to the end with s-dftd3 1.2. A reference call left out a buffer that this release writes to, which ended the test program with a segmentation fault.
