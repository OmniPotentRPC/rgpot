The reduced Python build removes a leftover `/tmp/rgpot-reduced-build` before it configures Meson, so a later free-threaded interpreter does not reuse a directory from another Meson.
