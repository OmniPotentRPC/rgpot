A pull request that changes the C++ code or its bundled headers now builds one x86-64 wheel and audits its instruction sets.
Until now the audit first ran on `main` or a tag, where it stopped the PyPI releases of 4.1.1, 4.2.0 and 4.3.0.
