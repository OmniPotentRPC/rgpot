An optional `GPU Simulator` workflow builds the long-range CUDA path and runs `lr_phys_test` on a simulated H100.
It runs on `workflow_dispatch` and weekly, not on pull requests.
It is generated from `ci/gha/gpu_sim.ncl`.
