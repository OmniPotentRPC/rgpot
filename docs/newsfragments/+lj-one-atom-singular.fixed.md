`LJPot` returns energy 0 for one atom in a singular short cell.
A finite positive volume still records a zero stress.
`GromacsPot` and `OpenMMPot` without an `engine_path` evaluate through `LJPot`.
A cell whose images fit the extent and the count still sums that atom's own translations.
An image extent or an image count past the cap raises for one atom and for a pair.
