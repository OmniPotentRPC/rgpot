`RgpotCalculator` takes `tile_short_cells`, which defaults to true.
A periodic cell whose perpendicular width is at most twice the cutoff is tiled when the flag is true.
Set the flag false to pass that cell to the kernel.
Pair kernels that sum every image then match the tiled energy and forces.
The cutoff remains the one the potential publishes.
