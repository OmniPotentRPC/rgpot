The potserv capabilities message now says whether a potential applies
periodic boundaries.
The ASE RPC calculator refuses stress on a fully periodic cell when that
value is unsupported.
When a server predates the field, the client reads the missing field as
unknown, and a stress request on a fully periodic cell is still sent when
the server reports the stress operation.
