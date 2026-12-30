# Neighbour list design

## Neighbour list design

This page says why the neighbour layers behave the way they do. The tutorial is [Neighbour lists](../tutorials/neighbour-list.md). The C ABIs are in [Neighbour-list C ABI](../reference/nlist_abi.md) and [Minimum-image wrap C ABI](../reference/minimage_wrap.md).

### Where the candidate pairs come from

The classical potentials do not bin atoms themselves. `rgpot::nlist::Neighbours` asks [linkcell](https://github.com/d-SEAMS/linkcell) for a row grid: the bins of one search, kept so the partners of a run of atoms can be read on demand. The grid is built for a closed search radius, the cutoff plus the skin, widened by a few units in the last place of the coordinates. linkcell measures a pair from coordinates it folded into the cell, and the walks measure it from the coordinates as given, so the two distances can differ in their last bits; the wider radius keeps every pair the walks would keep.

A stored list takes a pair on linkcell's own distance while that distance is clearly inside the radius and no periodic face is closer than twice the radius, where the pair has no other image in reach. It measures the others from the coordinates as given: a pair within a few units in the last place of the radius, and every pair of a shorter cell. linkcell takes a cell that is almost at right angles as exactly so, and there the margin at the radius also covers the entries it leaves out. The list holds the same pairs either way.

What a potential computes stays in rgpot. A row is reduced to its distinct partners and put in index order. The image of a pair is the one `Image` selects from the coordinates, and a walk keeps a pair when that image is inside the search radius. A stored list keeps the rows and releases the grid. A stored list is kept while every atom has moved by at most half the skin. A new box does not end it when the box brings no image into reach: any edge along an open axis, and, in an orthogonal cell, a periodic edge longer than the spread of the atoms along it by more than the search radius. A cluster in a box padded around its atoms therefore keeps its list while the box follows the atoms. A stream keeps the grid, which holds the bins and no pair, and reads rows from it a few thousand partners at a time. Both walk a row the same way, so a stream and a stored list give a potential the same pairs in the same order.

Three cases read no grid, because every pair is a candidate: an unbounded search; a fully periodic cell whose search radius reaches half the sum of its edge lengths; and a geometry linkcell cannot bin, a periodic cell far longer than its other widths or atoms too far apart for a bin index. The walks then take the pairs straight from the coordinates. linkcell reports the last case by status code, `LC_STATUS_TOO_MANY_CELLS` or `LC_STATUS_OVERFLOW`, and rgpot reads the code, not the message.

The search is declared to linkcell as a serialized `NeighborRequest` of the shared potential schema (`CppCore/rgpot/rpc/Potentials.capnp`): the radius as a loose cut with no skin, which is a closed boundary; a full shell; the periodic axes; one system with its atom count and lattice; and `excludeSelfImages`. The coordinates cross as a buffer of doubles and the rows come back in a buffer of `lc_row`. rgpot writes the request itself, word by word, so a build without Cap'n Proto declares its search the same way. The request has no field for the two things rgpot does to the geometry first, so they stay in the adapter: lengths far from one are scaled by a power of two, because linkcell accepts a cell determinant no smaller than `1e-18` in its own unit, and a diagonal cell is handed over by its edge lengths, because linkcell refuses a negative periodic edge.

### Slanted cells

One lattice has many cells: the vectors `b` and `b + 17 a` span the same one with `a`. The second cell is thin between its faces, and a search counts images by the distance between faces. In a cell written that way a search would visit many more images than the lattice needs, and at some slant use all the memory of the machine.

So `rgpot::nlist::reduceCell` (`rgpot/nlist/ReducedCell.hpp`) looks for the vectors with the widest face spacings before any search. Those spacings are a property of the lattice. The cost of a search, and the point where a cell is refused as too small for the cutoff, are then the same for every way to write the cell. `Neighbours`, `Table`, `Builder`, `Walk`, the image sums, EMT, MEAM and D2 all use it, and a cell that has the widest spacings already is searched as it is. The tabulated EAM of the Rust crate does the same in `eam_table.rs`. The Ewald and particle-mesh sums, the charges of the in-tree D4 and the lattice sums of MBD take the short vectors too, because a fixed number of wave vectors or mesh points resolves less along a longer vector.

The new vectors are integer combinations of the caller's. A search that hands out image indices multiplies them by those integers, so the caller reads indices of its own cell. Pair vectors, forces and the stress are Cartesian and need no change. An open axis is never mixed into a periodic one, because no image exists along it. A stored list keeps its integers while the cell deforms under it.

Energies agree between two ways to write a cell up to the rounding of the vectors themselves: a short vector that is the difference of two long ones has lost the digits they share. At vectors about 1e7 times longer than the spacings nothing useful is left, and the cell is refused with a message that asks for shorter vectors. A cell that is small or thin in every description is refused with a message that names the cutoff, before memory is allocated for its images.

`rgpot::nlist::visitHalfImages` (`rgpot/nlist/MultiImage.hpp`), which the tabulated EAM potentials use on a cell thinner than twice the cutoff, sums every image of every pair inside the cutoff, and an atom's own images. `visitInclusiveHalfImages` does the same and keeps a pair on the cutoff; the pair potentials and Sutton-Chen use it. On a short orthogonal cell the atoms are binned, each bin at least as wide as the cutoff, and the lattice shifts of a neighbour-bin pair are enumerated. Those bins visit a pair of atoms once for all of its images, which pays while most pairs have an image inside the cutoff. Where a pair has less than half an image on average, a cube with edges above about twice the cutoff, the sum reads the same linkcell row grid as a list, with an atom's own images kept. A sheared cell and a geometry the bins cannot cover read it too. A nearly empty cell and fewer than eight atoms stay with the bins, and so does an orthogonal cell when no linkcell library loads. Both ways give the same images. When the linkcell grid cannot bin, or the thread has already released the neighbour library, the walk takes every pair and every shift the cutoff can reach. Each image is measured again from the coordinates as given.

A coordinate that is not finite is refused on every cell with `std::invalid_argument`, and a failed update leaves the previous list and its generation as they were.

### Slabs and wires

A cell with one row of zeros is a slab, and a cell with two is a wire. A row of zeros is an open direction: no atom has an image along it, and the sum over the images runs along the other rows, whatever angle they make. The cell has no volume, so the call writes no stress.

`rgpot::nlist::ClosedInput` applies this rule before a kernel of finite range reads the cell. It puts a vector at right angles to the other rows in place of each row of zeros, so long that no interaction crosses it. `rgpot_engine_set_periodic` makes the same vector for an axis that a host names as open, so a row of zeros and a flag give one result.

| Kernel | One or two rows of zeros |
|----|----|
| LJ, Morse, Buckingham, Born, Mie, Sutton-Chen, EAM, MEAM, EMT, D2 | open directions |
| Stillinger-Weber, Tersoff, EDIP, Lenosky, CuH2, FeHe, water | open directions |
| CPMD's D2, QDO and D3(BJ) with `periodic` set | open directions |
| LJCluster, ZBL | no images in any cell |
| Metatomic | open directions, passed to the model |
| Ewald, PME, D4 and MBD with `periodic` set | an error: they need a volume |
| `GromacsPot` and `OpenMMPot` | open directions |

MBD sums its dipoles over the reciprocal lattice, and D4 takes its atomic charges from an Ewald sum. Neither has an open direction, so give the vacuum yourself and converge its length. D4 converges slowly: the energy of a flat NaCl layer still changes by 3.3e-4 eV when the vacuum grows from 200 to 800 Angstrom.

A cell of three zero rows has no direction to repeat along. The pair potentials, D2, `StillingerWeber`, `SWSi1985`, the Tersoff kernel for silicon carbide and the water models take it as a cluster. The metal potentials and the Fortran silicon kernels refuse it. Two rows along one line are refused.

### The linkcell library

`librgpot` compiles against one linkcell header and links nothing. The header is `third_party/linkcell/linkcell.h`, linkcell's C header at the commit `third_party/linkcell/PIN` names, so compiling `librgpot` downloads nothing for it.

An installed rgpot carries the library. Meson and CMake install `liblinkcell` and `libminimage` in the directory that holds `librgpot`, and the wheel holds both. The file is the one `RGPOT_LINKCELL_LIBRARY` or `RGPOT_MINIMAGE_LIBRARY` names while the build is configured. With no variable set, the build downloads the commit in `PIN` while it is configured and compiles it with cargo. A build that cannot do so, because it is offline or has no Rust toolchain, warns and installs `librgpot` alone. [Build options](../reference/build_options.md) describes `neighbour_libs` and `RGPOT_NEIGHBOUR_LIBS`, which turn this off. The Rust crate `rgpot-core` links linkcell into itself and loads nothing.

The first search loads the shared library. The loader tries, in order:

1.  the path given to `rgpot::nlist::setLinkcellLibrary`,
2.  the path in the environment variable `RGPOT_LINKCELL_LIBRARY`,
3.  `liblinkcell` in the directory that holds `librgpot`,
4.  `liblinkcell` in the library directory of the prefix rgpot was built for.

A program that links the static library holds the loader itself, as `potserv` does. It sits in another directory, and the last entry is the one that serves it.

A candidate is used when it loads, its `lc_abi_stamp` serves the header rgpot was compiled against (the same major and layout revision; the minor is reported and not compared), its `lc_row_ops_get` table has the row-grid operations rgpot calls, and its capabilities report open axes, a closed boundary on periodic cells, and every `NeighborRequest` field rgpot sets.

The loader resolves three symbols by name. They are `lc_abi_stamp`, `lc_abi_compatible` and `lc_row_ops_get`. The row-grid operations are called through that table. A set `RGPOT_LINKCELL_THREADS` adds `lc_set_threads`, described below. The first such candidate serves the rest of the process. When none does, the search throws `std::runtime_error`; the message names each candidate and why it was not used. There is no second search to fall back on.

Unset `RGPOT_LINKCELL_THREADS` makes no `lc_set_threads` call. A blank value does the same. The library keeps the width it chose. A positive integer is the thread count. The loader passes it to `lc_set_threads` once the library is accepted. The call is before any search. `1` runs each search on the calling thread and starts no linkcell thread. `0` is still passed to `lc_set_threads`. Linkcell treats `0` as unset, so the default Rayon pool comes back. A library with no `lc_set_threads` is refused. A negative integer is stored as one caller thread. Any other value refuses the library. The width is one per process.

`rgpot::nlist::linkcellStatus()` loads the library if it is not loaded and returns one line, `abi library=linkcell header=1.2.2 loaded=1.2.2 version=0.9.0 path`… status=verified=. Setting `RGPOT_LINKCELL_REPORT` prints that line to standard error when the library is loaded. The declarations are in `rgpot/nlist/Linkcell.hpp`.

The linkcell build reads `RGPOT_LINKCELL_SANITIZE`. Empty, the default, is the release library. `thread` rebuilds the standard library with `-Zsanitizer=thread` and `-Zbuild-std`, and links that shared library with the caller's clang. `__tsan_*` stays undefined, so the loader binds it to the runtime already linked into the interpreter. Any other value stops the build. Unless `LINKCELL_OPENMP` is already set, `thread` turns OpenMP off. The rgpot ThreadSanitizer job sets the value to `thread`. Other jobs leave the variable empty.

### Threads

Distinct `Table`, `Builder` and `Walk` objects may be used from different threads. One object is not shared. `build` may start an OpenMP team when `OMP_NUM_THREADS` is set and the system has at least 8192 atoms. A smaller system stays on the calling thread. The work is split into `OMP_NUM_THREADS` slices, and the threads the runtime starts take all of them. The stored index of the classical potentials is built on the same slices. From 8192 atoms, with more than one thread requested, a stencil of at least 4096 candidates and more candidates than atoms is joined in atom order. A shorter list stays on the calling thread. There each pair is read once and filed under both of its atoms in turn, which puts every row in index order without a sort. A team reads whole rows and sorts them, so the list matches one thread. A build inside another OpenMP region may get one thread and returns the same list. There is no mutable global. `rgpot_nlist_strerror` returns a literal.

The thread rules of the potentials are in [Thread safety](thread-safety.md).

### Where the design came from

`docs/neighbour_api_design.org` records the survey of vesin, JAX-MD, LAMMPS, ArborX, matscipy, ASE, freud and torch-nl, and the passes that produced this surface. `docs/neighbour_layer.org` records the kernel the classical potentials still use.
