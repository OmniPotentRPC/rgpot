The unit parser reads a token as a number only when all of it is one. `eV/2angstrom` was half an electronvolt, `nanoseconds` gave NaN and `0x10*eV` 16 eV; each is now refused as an unknown unit.
Whitespace no longer joins two symbols, so `m s` is an error and no millisecond, and a conversion factor of zero or infinity is refused.
