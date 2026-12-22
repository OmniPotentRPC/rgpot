The UMA package loader and the golden tests read ZIP and NumPy archives through one pair of headers, `ZipReader.hpp` and `NpzReader.hpp`.
The NumPy reader checks the CRC-32 of each member and names the archive and the array in its errors.
Library, CLI and crate behaviour are unchanged.
