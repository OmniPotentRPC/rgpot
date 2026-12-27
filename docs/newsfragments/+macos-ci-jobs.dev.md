The Rust core test job of CI builds the linkcell library that the EAM table tests load.
On macOS the C ABI stress test links the C++ library, the layout check reads mangled symbol names, and the EDIP test does not fuse the sum that it compares bit by bit.
