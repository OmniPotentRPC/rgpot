Windows builds of the linkcell and minimage libraries crashed under Wine, and on Windows when the loader rebased the DLL, at the first read of their thread local state.
The GNU linker had marked the TLS offset in those instructions as an address, and the loader added the rebase delta to it.
The build now drops those relocations, so the offset stays a displacement.
