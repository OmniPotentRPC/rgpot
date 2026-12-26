The ThreadSanitizer pytest step keeps the exit trap that was already set, so the
agent-ci gate still sees that step's result.
The Wine wrapper leaves `winedbg` unloaded, so a page fault returns instead of
waiting for the test timeout.
`RPCClientTest` checks a failed lazy connection on a closed loopback port
instead of a host name that waits on DNS.
