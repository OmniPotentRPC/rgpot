Documentation examples that link a static librgpot also link rocksdb when
another program in the build does.
The shortest link line meson recorded can omit rocksdb, and Mach-O then leaves
the cache object undefined.
Library behaviour is unchanged.
