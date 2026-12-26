A `potserv` that computes several calls at once now answers `calculateHessian`.
The pooled server had forwarded the Hessian-vector product but left the dense Hessian unimplemented.
