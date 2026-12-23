The `gpr` arm of `PotentialConfig` can name a fixed Gaussian-process model in the new `GprParams.model`: a trained state of gpridge or an archive of energies and gradients, with the options of the fit.
`GprParams.enginePath` names the engine library of the learning surrogate.
The documentation of `GprParams.sigmaHiFactor` and of `RgpotEngineGprGate` names positive infinity as the value that sets no upper bound; the default stays 20.
