The registry check retries a Catch2 --list-tests run that dies with a wine
client error.
A wineserver drop on the mingw-w64 job is transient.
The listing is tried up to three times, with a short pause.
Any other failure is still reported on the first try.
Library, CLI and crate behaviour are unchanged.
