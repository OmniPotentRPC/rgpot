The linkcell build reads `RGPOT_LINKCELL_SANITIZE`.
Empty, the default, keeps the release library.
`thread` rebuilds that library with `-Zsanitizer=thread` and `-Zbuild-std`.
`__tsan_*` stays undefined and binds to the interpreter runtime.
The rgpot ThreadSanitizer job sets the value to `thread`.
Any other value stops the build.
`thread` leaves OpenMP off unless `LINKCELL_OPENMP` is set.
