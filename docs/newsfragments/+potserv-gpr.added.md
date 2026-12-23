`potserv <port> GPR` serves a Gaussian-process model through `libgpridge`.
`configure` takes the `gpr` arm of a `PotentialConfig`, and each accepted call
replaces the model; `potserv <port> GPR:<path>` restores a trained state of
gpridge at the start. The reply of `calculate` carries the standard deviation of
the predicted energy in `PotentialResult.energyUncertainty`. A library that is
missing or speaks another ABI, a setting that the model cannot honour and a
geometry that it does not cover are errors that name the reason.
