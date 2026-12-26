A profile loader opens the file a library path names now. The
dynamic loader otherwise keeps the object it mapped for that
path, so a symlink that later points at another file would keep
the first engine. A missing path is left as given, and the load
error still names it.
