The result-cache key of `XTBPot` now also covers the SCC rescue switch, read at
each call.
A result cached with the rescue on is not served after `setSccRescue(false)` or
`rgpot_engine_set_scc_rescue` on the xtb engine, so a rescued energy is not
returned once the rescue is off.
