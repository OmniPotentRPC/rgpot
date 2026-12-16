The EAM cell-list bit compare uses the kernel exponential, the same
function the potential evaluates, so the last bit does not follow the
C library's exp.
EamExpEq checks that exponential on its own: a digest of its result bits,
its error against long double, and its distance from the C library's exp.
Library, CLI and crate behaviour are unchanged.
