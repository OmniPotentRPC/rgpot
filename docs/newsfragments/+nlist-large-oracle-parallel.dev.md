The large skewed-cell neighbour reference walks its pairs on several
threads.
One thread was spending minutes on that walk wherever the minimum-image
fold uses the software fused multiply-add, which is the MSVC path, and
the test then hit its timeout.
The pairs and the comparison are unchanged.
Library, CLI and crate behaviour are unchanged.
