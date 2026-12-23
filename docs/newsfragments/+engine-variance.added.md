The Rust engine loader returns the engine's uncertainty estimate: `EnginePotential` and `EngineSession` have `force_with_variance` and `force_batch_with_variance`, which return an `EnginePrediction`.
The handle of `EnginePotential::into_potential` writes that estimate to `output->variance`; it used to write 0.
