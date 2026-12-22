`rgpot::GPRPot` (`rgpot/GPRPot/GPRPot.hpp`, `PotType::GPR`) evaluates a
Gaussian-process model of a potential energy surface through `libgpridge`. It
restores a trained state that gpridge wrote (`gp-state.npz`) or fits a model to
a NumPy archive or to rows in memory, and returns the energy, the forces, the
variance of the energy, Hessian-vector products and the Hessian. The library is
opened at run time from `GPRConfig::library_path`, `GPRIDGE_LIBRARY` or the
loader path, and has to speak C ABI 1.26 or a later 1.x, which gpridge 1.0.0
and every later release does. A missing library, another ABI, an unusable file,
an element outside the training set, other atoms and a geometry far from every
training row throw `rgpot::GPRError` with a `GPRErrorCode`; a configuration that
contradicts itself throws `std::invalid_argument`.
