# Python package (PyPI)

## Python package (PyPI)

The `rgpot` package on [PyPI](https://pypi.org/project/rgpot/) ships manylinux (x86<sub>64</sub> and aarch64) and macOS wheels with:

- the potentials of `librgpot` through a **nanobind** extension (`rgpot._core`; `_core.abi3.so` with `Py_LIMITED_API` 3.12 when built on a GIL CPython \>= 3.12)
- Metatomic force evaluation via **dlopen** of a portable C-ABI engine plugin

The wheel build turns on the Fortran potentials, `with_expr`, `with_dftd3`, `with_dftd4` and `with_xckernel` (`[tool.meson-python.args]` in `pyproject.toml`).

This is separate from the Cap'n Proto RPC path (`potserv`). LJ needs only `numpy`; Metatomic needs the optional dependency stack below. `pip install 'rgpot[ase]'` adds ASE 3.23 or newer for `rgpot.ase`. The package declares free-threading support as beta. The free-threaded wheel is `cp314t` and imports with the GIL disabled. `cp315t` is not built: PyPI has no torch wheel for that tag. The `cp312` wheel is the stable-ABI build for the GIL interpreters 3.12 and newer. `cp310` and `cp311` get version-specific wheels. The bundled gfortran runtime is built for macOS 15, so the macOS arm64 wheels need macOS 15 or newer. Tests run on 3.13t, 3.14t, and 3.15t. ThreadSanitizer runs on 3.13t and 3.14t.

### Install

``` bash
pip install -U rgpot
# Metatomic path (provides the NEEDED shared libs at runtime):
pip install 'rgpot[metatomic]'
# equivalent:
# pip install torch metatomic-torch metatensor-torch metatensor-core vesin
```

### Install from the source package

Where PyPI has no wheel for a platform, `pip` builds rgpot from the source package. That needs a C++20 compiler, `gfortran`, `cargo`, `pkg-config` and OpenBLAS with its headers. On Ubuntu 24.04:

``` bash
sudo apt install g++ gfortran pkg-config libopenblas-dev python3-venv python3-dev
curl -sSf https://sh.rustup.rs | sh
pip install --no-binary rgpot rgpot
```

The build downloads torch and the metatensor and metatomic packages for the engine plugin. They stay in the temporary build environment, and the installed package needs only `numpy`.

Python 3.10, 3.11 and free-threaded 3.14 cannot use the stable ABI. Turn it off for them, with pip 22.1 or newer:

``` bash
pip install --no-binary rgpot --config-settings=setup-args=-Dpython.allow_limited_api=false rgpot
```

### Multi-ABI engines and torch floor

Engines live in the wheel as:

``` example
rgpot/lib/torch-X.Y/libmetatomic_engine.so
```

`rgpot.default_metatomic_engine_path()` imports `torch`, when it is installed, and picks the `torch-X.Y` directory that matches its version (same multi-ABI idea as metatomic-torch). It also accepts `librgpot_metatomic_engine.so` in that directory. When no matching directory exists it tries the other `torch-*` directories, then older single-engine layouts. Only when no bundled engine is found does it read `RGPOT_METATOMIC_ENGINE` or `METATOMIC_ENGINE`. It returns `None` when it finds nothing.

| Torch major   | Bundled engine (typical wheel)     |
|---------------|------------------------------------|
| 2.7 and newer | Supported (wheels ship 2.7–2.13)   |
| 2.6 and older | Not supported for Metatomic dlopen |

Optional dependency pins match the floor (`torch>=2.7`). List what the installed wheel actually contains:

``` python
import rgpot
print(rgpot.__version__)
print(rgpot.available_metatomic_engine_abis())
print(rgpot.default_metatomic_engine_path())
```

### Minimal LJ example

`evaluate_lj` uses the default `LJPot` parameters and returns `(energy, forces, variance)`.

``` python
import numpy as np
import rgpot

pos = np.ascontiguousarray([[0.0, 0.0, 0.0], [1.1, 0.0, 0.0]], dtype=np.float64)
types = np.ascontiguousarray([1, 1], dtype=np.int32)
box = np.ascontiguousarray(np.eye(3) * 10.0, dtype=np.float64)
energy, forces, variance = rgpot.evaluate_lj(pos, types, box)
print(energy, forces.shape)
```

### Pair parameters and the cutoff switch

`rgpot.LJPot` takes the `LJConfig` fields as keywords. `u0` is in eV; `cutoff`, `psi` and `switch_width` are in Angstrom. The defaults are the C++ ones (1, 15, 1 and 0). A positive `switch_width` replaces the shifted truncation with the C<sup>2</sup> quintic switch over the last `switch_width` Angstrom below the cutoff, so the energy, the force and the curvature reach zero there. A negative width or a width above the cutoff raises `ValueError`.

``` python
import numpy as np
import rgpot

pos = np.ascontiguousarray([[0.0, 0.0, 0.0], [1.1, 0.0, 0.0]], dtype=np.float64)
types = np.ascontiguousarray([1, 1], dtype=np.int32)
box = np.ascontiguousarray(np.eye(3) * 10.0, dtype=np.float64)
pot = rgpot.LJPot(cutoff=2.5, switch_width=0.5)
energy, forces, variance = pot(pos, types, box)
```

An `ExprPot` child given as a dict takes the same keys: `u0`, `cutoff`, `psi` and `switch_width` for `"lj"`, and `De`, `a`, `re`, `cutoff` and `switch_width` for `"morse"`. A key the dict leaves out keeps its default.

``` python
import rgpot

pot = rgpot.ExprPot("lj + morse", {
    "lj": {"kind": "lj", "switch_width": 0.5},
    "morse": {"kind": "morse", "cutoff": 6.0, "switch_width": 1.0},
})
```

### Metatomic dlopen

`evaluate_metatomic` takes `model_path`, `engine_path` and `device` as keyword-only arguments. `rgpot.has_metatomic_dlopen` is `True`, because every build has the frontend. The engine library is opened at runtime.

``` python
import numpy as np
import rgpot

# evaluate_metatomic imports torch first, when it is installed, so the
# engine's DT_NEEDED libs resolve to the same process image.
energy, forces, variance = rgpot.evaluate_metatomic(
    positions,   # (N, 3) float64 C-contiguous
    atom_types,  # (N,) int32
    box,         # (3, 3) float64
    model_path="model.pt",
    # engine_path=...  optional override; default uses torch-X.Y picker
    device="cpu",
)
```

To use a different engine, pass `engine_path`. `RGPOT_METATOMIC_ENGINE` and `METATOMIC_ENGINE` take effect only when no bundled engine is found, because `evaluate_metatomic` passes the bundled path explicitly.

### Related
