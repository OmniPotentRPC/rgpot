On Apple, a neighbour search during thread exit no longer calls linkcell.
That library's thread-locals are already gone, and the search then panics and
throws std::invalid_argument from a destructor.
The thread is marked exiting first, and buildGrid returns the every-pair result
instead of calling the library.
The grid is still freed.
