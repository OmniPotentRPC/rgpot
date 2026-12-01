# Static convenience lib; ships inside the librgpot umbrella (link_whole).
# The failure hooks are compiled only for a test build. A production
# library does not read RGPOT_TBLITE_FAIL_* on the force path.
_tblite_args = _args
if get_option('with_tests')
    _tblite_args += ['-DRGPOT_TBLITE_TEST_HOOKS']
endif
tblitepot = static_library(
    'tblitepot',
    'TBLitePot.cc',
    dependencies: _deps,
    cpp_args: _tblite_args,
    include_directories: _incdirs,
    pic: true,
    install: false,
)
