The MinGW wine wrapper stops a test once the Catch2 summary is the last line and
the output has been quiet, and the process has not exited.
Only a non-zero failed column is a failure.
A skipped or failed-as-expected row is not.
A test that stays up after printing that it passed was killed at the timeout.
A test stopped this way has a line on its stderr that says so.
Under meson test --interactive, --gdb, or meson setup, the wrapper shares meson's
process group, and it stops only its own descendants.
Library, CLI and crate behaviour are unchanged.
