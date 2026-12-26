The link check skips these ORCA DOI links: `10.1002/wcms.1606`, `10.1002/wcms.70019`, `10.1002/wcms.81` and `10.1063/5.0004608`.
`doi.org` redirects them to Wiley and AIP pages that answer non-browser clients with 403.
The Wine leftover check matches program names, so a harness command that merely contains the letters `ping` is not counted as a leftover.
The LJ7 tutorial step-count checks skip under ThreadSanitizer, because the tutorial records those counts for unsanitized BLAS kernels.
The per-atom tests ask for stress.
The wide cluster box test expects the padded open-box side.
