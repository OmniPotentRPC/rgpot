# rgpot-pair

Inlinable pair kernels from [rgpot](https://github.com/OmniPotentRPC/rgpot):
Lennard-Jones, Morse and the other unshifted cluster pair potentials as
plain functions over squared distances and flat coordinate arrays, plus
the Cambridge Morse, cluster Lennard-Jones and Gupta cluster energies
through the same C kernels that rgpot's C++ core uses.

The crate has no dependencies. Its build script compiles the C kernels in
`csrc/`, copies of `CppCore/rgpot` in the rgpot repository, with the `cc`
crate.

```toml
[dependencies]
rgpot-pair = "3"
```

```rust
let positions = [0.0, 0.0, 0.0, 1.1, 0.0, 0.0];
let mut gradient = [0.0; 6];
let energy = rgpot_pair::lj_gradient(1.0, 1.0, -1.0, &positions, &mut gradient);
assert!(energy < 0.0);
```

Licensed under MIT, as rgpot.
