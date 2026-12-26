The `librgpot` soversion moves from 12 to 13, because `LJConfig` gains `tail_correction` and `LJConfig` and `LJPot` grow.
Programs built against `librgpot.so.12` need a rebuild to load `librgpot.so.13`.
