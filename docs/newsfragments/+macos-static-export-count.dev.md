The rgpot export check does not apply the shared-library symbol
count to a static archive. nm on a Mach-O archive lists every global,
including names a dylib would hide, so the count of 79 does not
describe that file. The leak checks still run. Library behaviour is
unchanged.
