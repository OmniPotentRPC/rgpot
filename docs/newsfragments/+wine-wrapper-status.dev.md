`ci/gha/wine_wrapper.sh` exits with 128 plus the signal after a SIGTERM or a SIGINT, on every shell. With bash as `/bin/sh` it could exit with 255.
