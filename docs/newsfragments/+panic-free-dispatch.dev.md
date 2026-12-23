The dispatch of Hessians and of Hessian-vector products in `rgpot-core` carries the callback in the resolved request, so no path through it can panic.
`PotentialImpl::new` builds its handle without a fallible conversion.
