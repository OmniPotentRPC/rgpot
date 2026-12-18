EAMTablePot evaluates a periodic cell the neighbour grid cannot bin, such as a thin face beside very long axes, when a face is narrower than twice the cutoff.
That cell used to raise `std::invalid_argument`.
Every image inside the cutoff is summed, and an atom given outside the cell meets the same images.
