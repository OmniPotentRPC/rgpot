The unit parser takes the bohr, the hartree, the rydberg, the dalton, the electron mass and hbar from CODATA 2018, like the compile-time constants of `rgpot/units.hpp`.
Its table held the CODATA 2022 values with the digits of their uncertainty appended, so `unit_conversion_factor("bohr", "angstrom")` differed from `BOHR_TO_ANGSTROM` by 7e-10 of the value and a conversion from dalton was off by 1.4e-9.
`KB_EV` now has all digits of the exact constant.
