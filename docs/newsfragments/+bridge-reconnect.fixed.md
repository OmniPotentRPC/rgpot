A client of the C bridge (`pot_client_init`) connects again after its server restarted, or when the server starts only after the first calculation.
It kept the broken connection, so every later `pot_calculate` failed with `Peer disconnected.`.
A calculation whose connection breaks before the answer still fails, now with the address in the message, and is not sent a second time.
A second thread that uses a client gets a message instead of undefined behaviour.
