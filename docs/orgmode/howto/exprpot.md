# Compose potentials with ExprPot

## Compose potentials with ExprPot

`ExprPot` (meson `-Dwith_expr=true`) compiles an energy string over named child `Potential` objects with vendored OpenMM Lepton (`third_party/lepton`). There is no pixi muparser feature. One `ExprPot` is one `Potential`, so `PotentialHandle::from_impl` (which calls `rgpot_potential_new_eindir`) makes it one eindir objective for rgmin, rgsaddle, and anneal. Use the `from_impl` overload that takes the atom count, atomic numbers and box when the host reads the objective dimension. See [rgpot potentials as eindir objectives](eindir-anneal.md).

The Cap'n Proto schema describes the same tree as `ExprParams`: an expression and a list of `ExprTerm` children, each a name and a `PotSpec`, so a child can itself be an expression. `PotentialConfig` carries it as the `expr` arm, but `potserv` does not apply it. `configure` with that arm returns `ok = false` and a message that names the `expr` arm. In process, the C++ constructor and the Python class below are the way to build one.

### Named terms

The constructor takes an energy string and a `std::vector<rgpot::ExprPot::Term>`, where `Term` is `std::pair<std::string, std::unique_ptr<PotentialBase>>`. Each name in the string is that child's energy. `0.5*lj + morse` means half the Lennard-Jones energy plus the Morse energy on the same geometry.

``` cpp
#include "rgpot/ExprPot/ExprPot.hpp"
#include "rgpot/LennardJones/LJPot.hpp"
#include "rgpot/Morse/MorsePot.hpp"

#include <memory>
#include <vector>

int main() {
  std::vector<rgpot::ExprPot::Term> terms;
  terms.emplace_back("lj", std::make_unique<rgpot::LJPot>());
  terms.emplace_back("morse", std::make_unique<rgpot::MorsePot>());
  rgpot::ExprPot pot("0.5*lj + morse", std::move(terms));
  return pot.expression() == "0.5*lj + morse" ? 0 : 1;
}
```

When `-Dwith_dftd3=true`, `D3Pot` is an ordinary child:

``` cpp
#include "rgpot/D3Pot/D3Pot.hpp"
#include "rgpot/ExprPot/ExprPot.hpp"
#include "rgpot/LennardJones/LJPot.hpp"

std::vector<rgpot::ExprPot::Term> terms;
terms.emplace_back("lj", std::make_unique<rgpot::LJPot>());
terms.emplace_back("d3", std::make_unique<rgpot::D3Pot>());
rgpot::ExprPot pot("0.5*lj + d3", std::move(terms));
```

From Python, `rgpot.ExprPot(expression, terms)` takes a dict that maps each name to `'lj'`, `'morse'`, `'d3'` or `'d4'`, or to a dict with `kind` and that kind's fields. `rgpot.ExprPot` is `None` when the extension was built without `with_expr`; `rgpot.has_expr` reports it.

``` python
import numpy as np
import rgpot

pot = rgpot.ExprPot("0.5*lj + morse", {"lj": "lj", "morse": "morse"})
positions = np.array([[0.0, 0.0, 0.0], [1.5, 0.0, 0.0]])
box = np.diag([40.0, 40.0, 40.0])
energy, forces, variance = pot(positions, [18, 18], box)

e_lj, f_lj, _ = rgpot.LJPot()(positions, [18, 18], box)
e_morse, f_morse, _ = rgpot.MorsePot()(positions, [18, 18], box)
assert abs(energy - (0.5 * e_lj + e_morse)) < 1e-12
assert np.allclose(forces, 0.5 * f_lj + f_morse)
assert pot.d_energy_d_term("lj") == 0.5
```

A term name must be a Lepton identifier. The name grammar and every constructor failure are listed in [C++ potentials](../reference/cpp_potentials.md), under Expression of potentials.

### Analytic forces

At construct, Lepton compiles the energy once and `ParsedExpression::differentiate(name)` once per term. A force call evaluates each child, then applies the chain rule `F = sum_i (df/dE_i) F_i`. The variance is `sum_i (df/dE_i)^2 var_i`: a weighted sum of terms scales a variance by the square of the weight, as for independent errors. When any child variance is not finite, the variance is 0. There is no finite-difference force path. `dEnergyDTerm(name)` (Python `d_energy_d_term`) returns `df/dE_name` at the last child energies, and throws `std::invalid_argument` for a name that is not a term.

### What is a term

Terms are `unique_ptr<PotentialBase>` only. `D3Pot` and `D4Pot` are ordinary children (enable `-Dwith_dftd3` / `-Dwith_dftd4`). `XcKernel` is not a term: it is in-process XC collocation, not a `Potential`. Do not time `XcKernel` against pyeonclient; that is a category error.

### In-process LJ vs pyeonclient Matter

pyeonclient is the eOn algorithm layer (`Matter.relax`, Dimer, NEB). rgpot is the PES. A claim that `ExprPot` or `XcKernel` beats pyeonclient is a category error unless the race is the same geometry, same pot, and the same host job.

`scripts/time_lj_rgpot_vs_pyeonclient.py` times that race on workstation-a with repo defaults (no invented cheaper pot settings):

- Fixture: the `ExprPotTest` two-atom Ar pair (1.5 A, Z=18, 40 A box), default `LJConfig` (`u0` 1 eV, cutoff 15 A, `psi` 1 A).
- A: `rgpot::LJPot::operator()` via `CppCore/examples/time_lj_force.cc` (or the Python `rgpot.LJPot` binding).
- B: in-process pyeonclient `Matter` with `PotType.LJ` (not potserv RPC).
- C (optional, `-Dwith_expr=true`): `ExprPot("lj", {lj})` vs A.

The script exits unless the host name is listed in `RGPOT_REGEN_HOSTS` (comma-separated) or `TIME_LJ_ALLOW=1` is set. Its defaults are `--n 100000` timed calls and `--warmup 1000`. `time_lj_force` is built only with `-Dwith_examples=true`.

Build the helper (workstation-a only; release, repo options):

``` bash
pixi run meson setup bbdir-lj-bench \
  -Dwith_examples=true -Dwith_expr=true -Dwith_tests=false \
  -Dwith_rpc=false --buildtype=release
pixi run meson compile -C bbdir-lj-bench time_lj_force
python scripts/time_lj_rgpot_vs_pyeonclient.py \
  --a-bin bbdir-lj-bench/CppCore/time_lj_force
```

Measured on workstation-a (2026-09-04), `n_calls=1000000`, `warmup=5000`, same fixture and default `LJConfig`. Two consecutive runs of `scripts/time_lj_rgpot_vs_pyeonclient.py --a-bin time_lj_force`:

| Run | A `LJPot::operator()` (ns/call) | B pyeonclient `Matter.forces` (ns/call) | B/A |
|----|----|----|----|
| 1 | 32.8244 | 687.4060 | 20.94 |
| 2 | 30.8468 | 790.8451 | 25.64 |

A energy `-0.3203362431126247` eV; B energy `-0.3203362431126207` eV. B was pyeonclient 0.3.2 with `built_with_rgpot()` true, in-process (`B_rpc=no`), not potserv. C (`ExprPot("lj")`) was not measured: the helper was compiled without `-Dwith_expr=true`. This is not a claim that `XcKernel` beats pyeonclient.
