The Python ThreadSanitizer workflow exports `RGPOT_LINKCELL_THREADS`.
The workflow default is blank, and the rgpot ThreadSanitizer job passes `1`.
Unset or blank makes no `lc_set_threads` call.
A positive integer is the thread count.
`1` runs each linkcell search on the calling thread.
`0` is still passed.
Linkcell treats `0` as unset, so the default pool comes back.
A library with no `lc_set_threads` is refused.
A negative integer is stored as one caller thread.
Any other value refuses the library.
