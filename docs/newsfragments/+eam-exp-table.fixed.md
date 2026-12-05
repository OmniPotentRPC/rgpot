The cell-list EAM exponential table is one private copy in the
library. GCC emitted the inline array as a unique global, which
abi_symbols reported. The public C ABI is unchanged.
