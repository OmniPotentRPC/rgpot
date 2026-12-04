The OpenMP crossover benchmark sets MSYS to noglob on git commands
that peel a revision. The MSYS runtime otherwise turns HEAD^{tree}
into HEAD^tree, and rev-parse exits 128. Other MSYS tokens are kept.
Linux and macOS git ignore MSYS.
