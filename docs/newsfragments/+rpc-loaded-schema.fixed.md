An ASE RPC calculator reuses a Potentials schema this process
already loaded. Loading that schema id from a second path aborts
the interpreter. Installed schema files sit beside the ASE
package. Closing the calculator, or collecting it when the
interpreter exits, drops the RPC clients before the KJ loop shuts
down.
