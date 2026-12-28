The Linux jobs of CI run when GitHub has no Mac.
They waited for a job that built `potctl` on Linux and on macOS, and were skipped when its macOS half got no machine.
The macOS jobs now build `potctl` themselves.
The job that runs the tests under `OMP_THREAD_LIMIT` may take 45 minutes instead of 30.
