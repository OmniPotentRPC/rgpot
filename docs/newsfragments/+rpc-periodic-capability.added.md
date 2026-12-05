The potserv capabilities message now says whether a potential applies
periodic boundaries.
The ASE RPC calculator refuses stress on a fully periodic cell when that
value is unsupported.
An older server decodes as unknown, and a stress request on a fully
periodic cell is still sent when the server reports the stress operation.
