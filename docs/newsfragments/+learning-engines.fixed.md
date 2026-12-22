`rgpot::EnginePot` now lets an engine that exports `rgpot_engine_model_state` and `rgpot_engine_hint` learn: each force call and each batch ends with an incorporation boundary, which such an engine waits for before it answers from its model.
Its `paramsKey()` covers the geometries that the model took up, so the result cache never returns the answer of an older model, and a call with other atomic numbers or another box throws `std::invalid_argument` instead of reaching a model of the first system.
`ExprPot::paramsKey()` asks its terms on each call and follows a term that learns.
