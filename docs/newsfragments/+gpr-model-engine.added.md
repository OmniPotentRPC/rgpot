`libgpr_model_engine` serves the fixed Gaussian-process model of a `GprParams`
message through the engine ABI, with the variance of each energy, batches and
the analytic Hessian-vector product.
A message that sets `oracle` is refused.
