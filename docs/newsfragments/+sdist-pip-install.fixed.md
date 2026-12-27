`pip install` of the source package no longer stops with `library 'metatensor' not found`.
The build now looks for the metatensor and metatomic packages where it looks for torch: in every folder on the Python path, and not only in the one of the environment that is installed into.
