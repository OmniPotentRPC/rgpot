The test list parity selftest passes a CTest configuration when
the build records configuration types. The JSON listing then keeps
a test whose name contains spaces on a multi-config generator.
A Ninja Multi-Config probe covers that listing. When the listing
has no command for a test, the registry comparison reads it from
that configuration's branch of the CTest file, not NOT_AVAILABLE.
Library, CLI and crate behaviour are unchanged.
