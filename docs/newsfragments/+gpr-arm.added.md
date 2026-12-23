`rgpot::makePotential` builds an `rgpot::GPRPot` for the `gpr` arm of a `PotentialConfig` whose `GprParams.model` names a fixed model; it used to refuse the arm.
A `gpr` arm that sets `oracle`, which asks for a surrogate that learns from its calls, or that sets a field of that mode beside `model`, throws `std::invalid_argument` with the name of the field.
