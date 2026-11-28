project('linkcell-headers', 'c', version: '0.6.0', license: 'MIT')

# librgpot loads linkcell at run time; this dependency provides its API.
linkcell_headers_dep = declare_dependency(
    include_directories: include_directories('include'),
)
meson.override_dependency('linkcell-headers', linkcell_headers_dep)
