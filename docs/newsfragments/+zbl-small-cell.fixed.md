`ZBLPot` sums every image of a pair in a cell narrower than twice `cut_global`, and one atom in such a cell meets its own images.
It counted only the nearest image, so energy, forces and stress were wrong without an error.
The kernel version moves from 2 to 3, so cached results of the earlier kernel no longer match.
