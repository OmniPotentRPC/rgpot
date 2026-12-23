# GPRPot: pure consumer of libgpridge, resolved by dlopen.
# dl dependency reused from MOPACPot's subdir (added before this one).

gprpot = static_library(
    'gprpot',
    'GPRPot.cc',
    'detail/GpridgeApi.cc',
    'detail/ModelData.cc',
    dependencies: _deps_sans_core + [gpridge_headers_dep, mopac_dl_dep],
    cpp_args: _args,
    include_directories: _incdirs,
    pic: true,
    install: false,
)
