Documentation snippets that link a static librgpot on Darwin
name librocksdb.a after that archive. -lrocksdb selects the
dylib, whose C++ symbols are private, so the cache object stays
undefined. snappy, lz4, zstd, zlib, and gflags follow the
archive.
