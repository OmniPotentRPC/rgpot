`pip install` of the source package no longer stops with `library 'metatensor' not found`.
The build now looks for the metatensor and metatomic packages where it looks for torch: in every folder on the Python path, and not only in the one of the environment that is installed into.
The source package now holds the Fortran libraries that s-dftd3 and dftd4 need, with their licences.
Before, the build downloaded them with `git`. The build now also works where `git` is not installed.
