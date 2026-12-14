The large skewed-cell neighbour test runs on its own.
Its four-thread reference walk was sharing the MSVC runner with the other long
OpenMP tests, and that walk was killed at its timeout.
The pairs and the comparison are unchanged.
Library, CLI and crate behaviour are unchanged.
