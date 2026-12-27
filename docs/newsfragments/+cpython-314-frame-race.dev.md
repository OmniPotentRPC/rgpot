On CPython 3.14 the ThreadSanitizer pytest job suppresses a data race
whose top frame is `clear_gen_frame`, the interpreter write of a
generator frame's `previous` pointer read by `PyFrame_GetBack`.
A race whose top frame is in rgpot is still reported.
