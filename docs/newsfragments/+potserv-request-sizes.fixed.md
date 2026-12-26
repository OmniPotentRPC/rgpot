`potserv` refuses a request whose positions are not three values for each atom or whose cell is not nine values, and says how many it got.
It ignored a surplus coordinate, and with a shorter cell it read past the end of the list, so a client could get the energy of a cell that it never sent.
