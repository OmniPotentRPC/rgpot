A build that is given the linkcell and minimage libraries copies
them beside librgpot in the build tree. The same files are
installed beside the librgpot a Python package loads. A neighbour
search opens linkcell from that directory when
RGPOT_LINKCELL_LIBRARY is unset.
