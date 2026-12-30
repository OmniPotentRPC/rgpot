# Find the Ground State of an EON Structure

## Find the Ground State of an EON Structure

Atomistic workflows minimize. ASE relaxes structures with L-BFGS and FIRE. eOn (TheochemUI/eOn on GitHub) minimizes structures stored as EON `.con` files, and it can drive a potential that rgpot serves over RPC.

Goswami, Gunde, and Jónsson, Front. Chem. (2026), <doi:10.3389/fchem.2026.1807063>, is the enhanced climbing-image NEB paper for saddle searches on this stack. eOn, which runs those bands, is the Zenodo record <doi:10.5281/zenodo.18529495>.

L-BFGS and FIRE are *local* minimizers: they walk downhill to the nearest minimum. The nearest minimum is often not the one you want. This tutorial runs a local minimizer and two global minimizers, scipy's `dual_annealing` and `anneal`'s portfolio, from one disordered start on a 7-atom Lennard-Jones cluster (reduced units, global minimum `-16.505384`). The local minimizer is ASE's `LBFGSLineSearch`, because plain `LBFGS` has no line search and from this start the last bit of a dot product decides whether it converges, loses an atom or runs on. `tests/ase_vs_anneal.py` gives this table with anneal 0.14.0 from PyPI:

| Minimizer | Final energy | Evaluations |
|----|----|----|
| ASE `LBFGSLineSearch` (local) | -15.533053 | about 150 forces |
| scipy `dual_annealing` (global) | -16.505377 | about 17000 energies |
| `anneal` portfolio (global) | -16.505377 | about 77000 energies, 16000 gradients |

The energies are the same on every OpenBLAS kernel tried. The numbers of steps and evaluations depend on the machine and the library versions. The portfolio also tries a point with all atoms in one place. The potential refuses it, and `anneal` warns that it scored the failed calls as the worst value.

L-BFGS converges in a basin above the global minimum. Both global searches reach the global minimum. The script prints `RESULT: PASS` when `anneal` ends within 0.05 of the global minimum and no higher than scipy, and `RESULT: FAIL` otherwise.

Whether a portfolio search finds the minimum depends on its budget and its seed. Of the seeds 1 to 11, from this start:

| Budget in evaluations | Seeds that reach the global minimum |
|-----------------------|-------------------------------------|
| 15000                 | 2                                   |
| 30000                 | 8                                   |
| 60000                 | 10                                  |
| 120000                | 11                                  |

The script runs with a budget of 120000.

### What you will need

- [pixi](https://pixi.sh) (manages the toolchain) and git, on Linux or macOS
- The `anneal` and `readcon` Python modules: the `rpctest` environment holds their released wheels
- For Step 4 and the second script, `tests/data/tiny_cuh2.con`, which is `resources/test/tiny_cuh2.con` of readcon-core

One command runs the comparison:

``` bash
cd rgpot
pixi run -e rpctest ase-anneal-compare
```

`ase-anneal-compare` runs `scripts/ase_anneal_compare.sh`. It builds `potserv` and the `rgpot` Python package of your checkout in `$RGPOT_BUILD_DIR` (default `build-stack`). It builds the `linkcell` and `minimage` libraries that `librgpot` loads at run time there too, unless `RGPOT_LINKCELL_LIBRARY` and `RGPOT_MINIMAGE_LIBRARY` name them. It then runs `tests/ase_vs_anneal.py` and `tests/con_relax_demo.py`. Set `ANNEAL_SRC` or `READCON_SRC` to a checkout of `anneal` or `readcon-core` to build its module with maturin and use it in place of the released one. Set `CON_FILE` to relax another structure of copper and hydrogen.

### Step 1: drive an rgpot potential from Python

The in-process calculator is `rgpot.ase.RgpotCalculator`. The Cap'n Proto calculator is `rgpot.ase.RgpotRpcCalculator`. It talks to the same `potserv` RPC server the eOn client connects to, so Python and eOn evaluate the same energies and forces. The old `ase_calculator.RgpotCalculator` import warns and re-exports it. Point the RPC calculator at a potential and it launches the server:

``` python
import numpy as np
from ase import Atoms
from rgpot.ase import RgpotRpcCalculator

calc = RgpotRpcCalculator.spawn(server_bin="path/to/potserv", potential="LJ")

start = np.random.RandomState(1).uniform(-2.3, 2.3, size=(7, 3))
atoms = Atoms(numbers=[0] * 7, positions=start, cell=[40, 40, 40])
atoms.calc = calc

print("start energy:", atoms.get_potential_energy())   # 19.8379
```

Use `spawn` as a context manager (`with RgpotRpcCalculator.spawn(...) as calc:`) to stop the managed server on exit.

### Step 2: local relaxation stops at the nearest minimum

``` python
from ase.optimize import LBFGSLineSearch

LBFGSLineSearch(atoms).run(fmax=1e-3)
print("local L-BFGS energy:", atoms.get_potential_energy())   # -15.5331
```

L-BFGS converges to a minimum at -15.5331, with all seven atoms still in the cluster. It takes about 85 steps; the exact number depends on the machine. This minimum is not the global one. The LJ7 global minimum, the pentagonal bipyramid at `-16.505384`, sits in a different basin; from this start a local minimizer does not cross into it.

### Step 3: search for the global minimum

`AnnealRunner` wraps `anneal`'s portfolio optimizer (the method of the INFORMS Journal on Computing paper: Thompson-allocated basin hopping, differential evolution, generalized simulated annealing, parallel tempering, GLE-Langevin) behind `run()`. It is not an `ase.optimize.Optimizer`. `AnnealOptimizer` is the deprecated name. It uses the rgpot forces as the gradient:

``` python
from rgpot.ase import AnnealRunner

atoms.set_positions(start)              # back to the disordered start
opt = AnnealRunner(atoms, budget=60000, seed=11, pad=3.0)
opt.run()
print("anneal energy:", opt.get_potential_energy())   # -16.5054 with anneal 0.14.0
print("evaluations:", opt.nevals)                     # 47560 with anneal 0.14.0
```

This run ends in the global minimum, and so does each of the seeds 1 to 10 with this budget. With `budget=15000` one of these eleven seeds reaches it, and seed 11 ends at -15.5331, the minimum the local search found. `tests/ase_vs_anneal.py` runs L-BFGS, scipy's `dual_annealing` and the portfolio side by side. When to pick a local or a global minimizer is in [Local and global minimization](../explanation/global-optimization.md).

### Step 4: start from a `.con` file

EON workflows start from a structure on disk. `atoms_from_con` reads an EON `.con` file into `ase.Atoms` through `readcon-core` – the files eOn reads and writes. It is in `CppCore/rgpot/rpc/ase_helpers.py`; put `CppCore/rgpot/rpc` on `PYTHONPATH` to import it:

``` python
from ase_helpers import atoms_from_con
from rgpot.ase import RgpotRpcCalculator

calc = RgpotRpcCalculator.spawn(server_bin="path/to/potserv", potential="CuH2")
atoms = atoms_from_con("tests/data/tiny_cuh2.con", calc=calc)
print(atoms.get_chemical_symbols())          # ['Cu', 'Cu', 'H', 'H']
print("energy:", atoms.get_potential_energy())   # -6.474709

# The cell comes from the .con; override it with a larger box when needed.
atoms = atoms_from_con("tests/data/tiny_cuh2.con", cell=[15, 20, 30], pbc=False)
```

Relaxing it is the same `run()`: rattle the structure, then walk it back to the minimum the `.con` recorded:

``` python
from ase.optimize import LBFGS

atoms.calc = calc
atoms.rattle(stdev=0.15, seed=1)
LBFGS(atoms).run(fmax=0.02)
print("relaxed energy:", atoms.get_potential_energy())   # back to -6.474709
```

`tests/con_relax_demo.py` runs this round-trip.

### Visualize the minimization on the (s, d) landscape

Two complementary views. First, sample the surface densely: a probe atom moved through the x-y plane near a lone atom (a shallow well) and a bound pair (a deeper well) gives a 2D Lennard-Jones double well. ASE LBFGS started in the shallow basin stops there; anneal's portfolio reaches the deep one. `pes-double-well` runs `tests/pes_double_well.py` and writes `docs/orgmode/_static/pes_double_well.png`.

``` bash
pixi run -e rpctest pes-double-well
```

<figure>
<img src="../../orgmode/_static/pes_double_well.png" />
<figcaption>rgpot LJ double well (densely evaluated 2D PES). ASE LBFGS (red) stops in the shallow left basin at -2.0; anneal's global portfolio (orange star) reaches the deep right basin at -3.0.</figcaption>
</figure>

Second, for an EON minimization, \`\`rgpycrumbs eon plt-min\`\` renders the actual trajectory on a gradient-enhanced 2D landscape: progress \`\`s\`\` toward the minimum against lateral deviation \`\`d\`\`, with the energy surface fitted from the path. \`\`tests/eon<sub>minlandscape</sub>.py\`\` runs \`\`eonclient\`\` LJ7 minimizations and plots the lowest one (energies capped with \`\`plt-min –energy-cap-window\`\` so the colorbar resolves the well):

``` bash
pixi run -e eonviz eon-min-landscape
```

<figure>
<img src="../../orgmode/_static/eon_min_landscape.png" />
<figcaption>An EON LJ7 minimization on the (s, d) landscape: the path descends from the start (initial) to the minimum eonclient reached (minimized), and the surface energy is shown relative to that minimum.</figcaption>
</figure>

Why `eonviz` is its own pixi environment is in [Local and global minimization](../explanation/global-optimization.md).

### Where to go next

- Swap `potential="LJ"` for `CuH2`, `XTB`, `TBLite`, or `Metatomic:<model>` (for

example a PET-MAD model); the calculator stays the same, only the server backend changes, and the same server serves eOn. `XTB`, `TBLite` and `Metatomic:<model>` need a `potserv` built with `with_xtb`, `with_tblite` or `with_metatomic`.

- Read [External Integration Guide](../howto/integration.md) for how eOn

links rgpot's RPC server from C++.

- Read [rgpot potentials as eindir objectives](../howto/eindir-anneal.md)

for how an rgpot potential becomes an `anneal` objective with no glue code.
