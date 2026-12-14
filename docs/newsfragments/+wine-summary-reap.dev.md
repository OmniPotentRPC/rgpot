The MinGW wine wrapper stops a test once the Catch2 summary is the last line and
the output has been quiet, and the process has not exited.
Only a non-zero failed column is a failure.
A skipped or failed-as-expected row is not.
A test that stays up after printing that it passed was killed at the timeout.
Library, CLI and crate behaviour are unchanged.
