The long-range CUDA object builds with nvcc `-arch=compute_90` instead of `-arch=sm_70`.
CUDA 13 no longer targets sm_70.
The object carries PTX that the driver compiles for the device at load time, so it needs a device of compute capability 9.0 or newer.
