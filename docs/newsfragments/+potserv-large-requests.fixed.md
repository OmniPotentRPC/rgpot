`potserv` answers every request that fits in one message: up to about 1.3 million atoms for a Hessian-vector product and 2.4 million for energy and forces.
It read the lists of a request more than once, and refused a Hessian-vector product from about 1000 atoms, and energy and forces from about 1.2 million, with `Exceeded message traversal limit`.
