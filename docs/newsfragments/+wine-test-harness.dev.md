The MinGW wine job runs the MEAM stress bench error check through the exe wrapper.
Wine tests run through ci/gha/wine_wrapper.sh, which writes the program stdout and stderr after wine returns.
A SIGTERM during that run writes the same streams and exits with wine's status, or with 128 plus the signal.
A finished test waiting on a pipe that wineserver still holds is the suspected hang this avoids.
Library, CLI and crate behaviour are unchanged.
