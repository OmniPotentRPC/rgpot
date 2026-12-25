`MEAMPot`, `LJClusterPot` and `D2CpmdPot` throw `std::invalid_argument` for a coordinate that is NaN or infinite. They left the atom out and returned the energy of the others.
