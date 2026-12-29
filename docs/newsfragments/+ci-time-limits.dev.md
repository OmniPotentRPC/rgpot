The Meson and CMake test jobs and the job that runs the tests under `OMP_THREAD_LIMIT` may take 45 minutes instead of 30.
On a slow machine they were stopped although no test had failed.
