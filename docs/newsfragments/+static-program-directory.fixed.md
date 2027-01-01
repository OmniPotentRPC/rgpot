A Linux program that links rgpot statically finds `liblinkcell`, `libminimage` and `librgpot_mpi` in its own directory when a shell starts it by name from `PATH`.
Before, it looked there only when it was started with a path, so its first neighbour search raised an error that named no library beside the program.
The same holds for a program that was started with a relative path and changed its directory before the first search.
macOS did this already.
Through a symbolic link, macOS looks beside the program and not beside the link.
