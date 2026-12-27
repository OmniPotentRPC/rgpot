The OpenMM session refuses a slanted periodic cell on the platform `Reference`, which is its default, and names `CPU` as an alternative.
OpenMM leaves out pairs in some slanted cells on that platform, so the energy and the forces were wrong without an error.
