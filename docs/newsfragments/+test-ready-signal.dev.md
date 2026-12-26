The `wine_wrapper_signal` test no longer fails at random. Its signal could stop the `touch` that reports the test program as ready, and the shell then printed "Terminated" among the output.
