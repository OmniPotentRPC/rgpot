The OpenMP crossover provenance tests set MSYS to noglob before
calling git. The MSYS runtime otherwise turns HEAD^{tree} into
HEAD^tree, and rev-parse exits 128.
