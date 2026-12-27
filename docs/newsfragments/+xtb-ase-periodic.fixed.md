`RgpotCalculator` refuses a periodic cell for `rgpot.XTBDlopen`, which returned the energy of the open molecule without an error.
The message names the periodic GFN1-xTB and GFN2-xTB that rgpot has, TBLite through `potserv`.
`XTBDlopen.caps()` now reports `periodic` and `stress` as false.
