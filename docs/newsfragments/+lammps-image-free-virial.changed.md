`rgpot.lammps.FixExternal` raises `ValueError` on a periodic LAMMPS box
when `virial="auto"` and the potential reports `caps()["periodic"]` as
false, for example `rgpot.LJClusterPot` or `rgpot.D3Pot`. Such a
potential sums no periodic image, so its stress would drive `fix npt`
with the pressure of the isolated atoms. Pass `virial="none"` to run it
with a zero virial.
