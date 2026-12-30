# Neighbour lists

## Neighbour lists

The public neighbour query has the same columns in C++, C and Cap'n Proto. The C ABI of that query is version 4, in `CppCore/rgpot/nlist/rgpot_nlist.h`. `rgpot_nlist_request_init` sets the defaults, `bytes` is the struct size, and `rgpot_nlist_strerror` names a code. Positions and the cutoff share a length unit. The library does not convert. The cell is nine doubles, lattice vectors as rows, the same order as an ASE cell written row-major. A pair vector is `r_j - r_i + S H` for the positions as passed. The periodic components are folded into the cell before the search, and `S` is reported for the unfolded positions. That holds for a fresh search; a kept list is different, as described under the skin in C below. An atom is never paired with itself at shift zero.

A pair list is a half shell or a full shell. A cluster of four is a different type and stores the full interaction set. A request cannot be both. `build` and `Builder` store the pairs. `Walk` streams them. There is no mode that stores nothing.

The compiled copies of these programs are `CppCore/examples/nlist_lj.cc`, `nlist_threebody.cc`, `nlist_metatomic.cc`, `nlist_c.c`, `nlist_batch.cc`, `nlist_verlet.c`, `nlist_stream.cc` and `nlist_rust/main.rs`. The C++ declarations are in `CppCore/rgpot/nlist/NeighbourList.hpp`.

### A half-list pair potential

The default query is a half shell, a strict cutoff (`distance < cutoff`) and periodic boundaries. At the Lennard-Jones minimum the half list holds one pair and the energy is -1.

``` cpp
#include "rgpot/nlist/NeighbourList.hpp"

#include <cmath>
#include <cstdio>

int main() {
  const double r = std::pow(2.0, 1.0 / 6.0);
  const double positions[] = {0, 0, 0, r, 0, 0};
  const double box[9] = {40, 0, 0, 0, 40, 0, 0, 0, 40};
  rgpot::nlist::Query query;
  query.cutoff = 2.5;
  rgpot::nlist::Table table;
  rgpot::nlist::build(table, positions, 2, box, query);
  rgpot::nlist::View pairs = table.view();
  double energy = 0.0;
  for (std::size_t k = 0; k < pairs.first.size(); ++k) {
    const double sr = 1.0 / pairs.distance[k];
    const double sr2 = sr * sr;
    const double sr6 = sr2 * sr2 * sr2;
    energy += 4.0 * (sr6 * sr6 - sr6);
  }
  std::printf("pairs %zu energy %.6f\n", pairs.first.size(), energy);
  return pairs.first.size() == 1 && std::abs(energy + 1.0) < 1e-12 ? 0 : 1;
}
```

It prints:

``` example
pairs 1 energy -1.000000
```

`pairs` is a set of spans into `table`. The next `build` into that table invalidates it. `Builder` keeps its table while atom moves and the image shifts, including both signs of the stencil, stay inside the skin and the query is unchanged. Positions may lie any whole number of cells outside the box. The builder folds periodic coordinates in fractional space before it searches. The skin test measures each atom from the image of its reference nearest it, so whole-cell drift and a step across a face of the cell count as the step alone. Their shifts follow the positions of each update, so `r_j - r_i + S H` stays the pair vector.

### A three-body angle

Ask for a full shell and read the vectors out of one atom. Two orthogonal bonds give a dot product of zero. A cluster of four is `query.shape = rgpot::nlist::Cluster4{}`. The mask uses the low four bits. When a pair appears for more than one of the four central atoms, the vector and the distance belong to the lowest set bit.

### What metatomic copies

Metatomic wants five label columns and a vector array of shape `(pairs, 3)`. Leave distances off and copy only the labels. The vectors stay in the table.

``` cpp
query.shape = rgpot::nlist::Pairs{rgpot::nlist::Shell::Full};
query.cut = rgpot::nlist::Cut::Strict;
query.fields.distances = false;
```

### C, without C++

Call `rgpot_nlist_request_init` before setting the cutoff. A zeroed request is an abi error (`RGPOT_NLIST_ERR_ABI`), not a nonperiodic list. `bytes` is the size of the struct the caller compiled. New fields, if any, are appended. The result is the same columns, in caller-owned arrays. A null result pointer, or a buffer with `cap` 0, reports the size in `needed`. A null column pointer skips that column; a requested column with a null pointer returns `RGPOT_NLIST_NULL`. A short buffer returns `RGPOT_NLIST_SHORT` and `rgpot_nlist_strerror` names it. A cluster with `shell` left at half returns `RGPOT_NLIST_SHAPE`.

``` c
#include "rgpot/nlist/rgpot_nlist.h"

#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>

int main(void) {
  const double r = pow(2.0, 1.0 / 6.0);
  const double positions[] = {0, 0, 0, r, 0, 0};
  const double box[9] = {40, 0, 0, 0, 40, 0, 0, 0, 40};
  rgpot_nlist_request request;
  rgpot_nlist_request_init(&request);
  request.cutoff = 2.5;
  request.want_shifts = 0;
  request.want_vectors = 0;
  size_t count = 0;
  size_t needed = 0;
  int32_t rc = rgpot_nlist_build(positions, 2, box, &request, NULL, &count, &needed);
  if (rc != RGPOT_NLIST_OK || needed != 1) {
    fprintf(stderr, "probe: %s\n", rgpot_nlist_strerror(rc));
    return 1;
  }
  int32_t first[1];
  int32_t second[1];
  double distance[1];
  rgpot_nlist_soa soa;
  memset(&soa, 0, sizeof soa);
  soa.bytes = sizeof soa;
  soa.first = first;
  soa.second = second;
  soa.distance = distance;
  soa.cap = needed;
  rc = rgpot_nlist_build(positions, 2, box, &request, &soa, &count, &needed);
  printf("%s: %zu pair, %d-%d at %.6f\n", rgpot_nlist_strerror(rc), count, first[0],
         second[0], distance[0]);
  return rc == RGPOT_NLIST_OK ? 0 : 1;
}
```

It prints:

``` example
ok: 1 pair, 0-1 at 1.122462
```

The walk (`rgpot_nlist_walk_open`, `rgpot_nlist_walk_pull`, `rgpot_nlist_walk_close`) borrows `positions` and `box` until `rgpot_nlist_walk_close`. `rgpot_nlist_walk_pull` writes at most `cap` pairs into the caller arrays. The walk does not store the pairs of the whole system.

A Rust caller uses the same ABI. `CppCore/examples/nlist_rust/main.rs` declares the structs and functions by hand. It does not run bindgen.

### A stream in another process

The schema declares `Potential.neighbours`. It takes a `ForceInput` and a `NeighborRequest` and returns one `NeighborList`. `potserv` does not implement this method yet. `mode` 1 (the default) returns one stored chunk. `mode` 2 is a stream that honours `cursor` and `limit`. `cursor` is the pair index this chunk starts at. `limit` is the maximum pairs in the reply; 0 means 4096 on a stream. The reply sets `more` and `next`. The client sends `next` back as `cursor` until `more` is false. `status` 0 is success. `message` is a sentence otherwise, and the lists are empty.

`nlist_stream` is a client and a server in two processes on one socket. It sends `NeighborRequest` and `NeighborList` messages over that socket without the RPC layer. The server slices a stored list. The client checks each chunk against a build of the same geometry.

### Several systems

Systems that do not interact are one `Systems` value: concatenated positions, a count per system and a box per system. `build` into a `Batch` returns pairs whose indices address that concatenation, and `system` says which system owns each pair. `rgpot_nlist_build_systems` and `NeighborRequest.systems` carry the same query.

### A skin in C

A positive skin with a strict cut returns `RGPOT_NLIST_SKIN`. The list would have no buffer. `rgpot_nlist_builder_open`, `rgpot_nlist_builder_update` and `rgpot_nlist_builder_close` keep the list under the rule of `Builder` and set `reused` when it was kept. On a kept list only `shift` is rewritten, relative to the positions of this call; `vector` and `distance` are stale and still describe the geometry of the last search until a full rebuild. That is while the request is unchanged and the atom moves fit in the skin together with the image moves of a cell change, at both signs of the stored shifts. Each atom is measured from the image of its reference nearest it, so moving an atom by whole cells keeps a pair list; a cluster list is searched again. With a skin of 0 the list is kept only when the folded coordinates and `box9` did not change. `nlist_verlet.c` is that loop.

### Next steps

Which objects may be shared across threads, and where this design came from, are in [Neighbour list design](../explanation/neighbour-lists.md). Every function and code is listed in [Neighbour-list C ABI](../reference/nlist_abi.md).
