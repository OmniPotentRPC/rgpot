`LJPot` returns energy 0 for one atom in a singular short cell.
A finite positive volume still records a zero stress for that call.
`GromacsPot` and `OpenMMPot` without an `engine_path` evaluate through `LJPot`.
When the images fit the extent and the count, `LJPot` still sums that atom's
own translations.
An image extent or an image count past the cap raises for one `LJPot` atom
and for a pair.
