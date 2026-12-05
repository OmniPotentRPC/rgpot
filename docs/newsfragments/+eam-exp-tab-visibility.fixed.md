The cell-list EAM exponential table is no longer a dynamic symbol of
the shared library. GCC emitted the inline array as a GNU unique
symbol, and the ABI check treated that detail name as a new export.
