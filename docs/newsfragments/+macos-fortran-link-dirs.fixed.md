An installed static rgpot on Apple adds the gfortran runtime directory when a
C++ consumer configures, so the link can find libemutls_w.
That directory is not stored in the exported targets file.
