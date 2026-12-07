# Generated target: .github/workflows/gpu-sim.yml
let S = import "lib/steps.ncl" in
let P = S.pins in
{
  name = "GPU Simulator",
  # Optional and not a required check. A cold run takes about 17 minutes,
  # most of it building the simulator, so it runs on demand and weekly and
  # not on pull requests.
  on = {
    workflow_dispatch = {},
    schedule = [{ cron = "0 6 * * 1" }],
  },
  concurrency = S.concurrency_cancel,
  permissions = { contents = "read" },
  jobs = {
    lr-cuda = {
      name = "lr_phys_test (CUDA 13.0 and simulated H100)",
      "runs-on" = "ubuntu-24.04",
      "timeout-minutes" = 90,
      steps = [
        {
          uses = P.checkout_gpu_sim,
          with = { "fetch-depth" = 0, "persist-credentials" = false },
        },
        S.linkcell_runtime,
        # Before pixi, so the simulator is built with the runner's compiler.
        {
          name = "Set up the simulated GPU and CUDA toolkit",
          uses = P.setup_pantheonsim,
          with = { gpu = "nvidia/h100", "cuda-toolkit" = "13.0" },
        },
        S.setup_pixi_default "devbld",
        S.run_pixi m%"
          meson setup bbdir \
            -Dwith_tests=true \
            -Dwith_examples=false \
            -Dwith_xtensor=false \
            -Dwith_eigen=false \
            -Dwith_rpc=false \
            -Dwith_cache=false \
            -Dwith_long_range=true \
            -Dwith_cuda=true
          meson compile -C bbdir -j 3 lr_phys_test
          grep -q -- '-arch=compute_90' bbdir/build.ninja
        "%
        & {
          name = "Configure and build",
          env = { LIBRARY_PATH = "/usr/local/cuda-13.0/lib64" },
        },
        S.run_pixi m%"
          exe=$(find bbdir -type f -name lr_phys_test -perm -u+x | head -n 1)
          set +e
          vgpu run --gpu nvidia/h100 --counters "$exe" > test.out 2> test.err
          rc=$?
          set -e
          tail -n 5 test.out
          grep '^FAIL ' test.err || true
          if [ $rc -ne 0 ]; then
            tail -n 30 test.err
            echo "::error::lr_phys_test exited with $rc"; exit 1
          fi
          grep -q '^lr_phys_test ok$' test.out
          if grep -q '^FAIL ' test.err; then
            echo "::error::lr_phys_test reported failures"; exit 1
          fi
          # A wrong-architecture run can print a VirtualGPU error and still
          # exit 0, and without a device the test passes on the host path.
          grep -q 'virtual GPU platform initialized: 1 x nvidia/h100' test.err
          if grep -q 'VirtualGPU error' test.out test.err; then
            echo "::error::simulator error"; exit 1
          fi
          # The simulator logs one counters line per kernel launch. The test
          # launches each of the three kernels once on the device.
          total=$(grep -c '\[vgpu\]\[counters\]' test.err || true)
          echo "kernel launches: $total"
          miss=
          for k in ewald_real_kernel damp_kernel pair_sum_kernel; do
            n=$(grep -cE "\[vgpu\]\[counters\] .*${k}" test.err || true)
            echo "$k: $n"
            [ "$n" -eq 1 ] || { echo "::error::expected one $k launch, got $n"; miss=1; }
          done
          [ -z "$miss" ]
          [ "$total" -eq 3 ] || { echo "::error::expected 3 kernel launches, got $total"; exit 1; }
        "%
        & { name = "Test" },
      ],
    },
  },
}
