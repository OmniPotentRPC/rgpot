# shellcheck shell=bash
# Build this checkout for the scripts of the molecular tutorial. Sourced, with
# ROOT set to the checkout, by scripts that run in the rpctest environment.
#
# potserv and the rgpot Python package are built in RGPOT_BUILD_DIR (default
# build-stack) and installed below it, so the environment holds only what pixi
# put there. Sets STACK_BUILD and exports RGPOT_POTSERV_BIN and PYTHONPATH.
#
# librgpot loads linkcell and minimage at run time. The commits it was compiled
# against are built below the same directory, unless RGPOT_LINKCELL_LIBRARY or
# RGPOT_MINIMAGE_LIBRARY names a library.
#
# anneal and readcon are the released wheels of the environment. ANNEAL_SRC or
# READCON_SRC, set to a checkout, builds that one with maturin and puts its
# module in front of the released one.

STACK_BUILD="${RGPOT_BUILD_DIR:-$ROOT/build-stack}"
_stack_site="$STACK_BUILD/prefix/python"
_stack_sources="$STACK_BUILD/from-source"

if [ ! -f "$STACK_BUILD/build.ninja" ]; then
    meson setup "$STACK_BUILD" "$ROOT" --prefix "$STACK_BUILD/prefix" \
        -Dpython.platlibdir=python -Dpython.purelibdir=python \
        -Dwith_rpc=true -Dwith_python=true --buildtype=release
fi
meson compile -C "$STACK_BUILD"
meson install -C "$STACK_BUILD" --no-rebuild --skip-subprojects --quiet

# The scripts write VARIABLE=path to the file GITHUB_ENV names.
_stack_neighbour() {
    local variable="$1" script="$2" record="$STACK_BUILD/neighbour.env"
    [ -z "${!variable:-}" ] || return 0
    : >"$record"
    RUNNER_TEMP="$STACK_BUILD" GITHUB_ENV="$record" bash "$ROOT/ci/gha/$script"
    export "$(cat "$record")"
}
_stack_neighbour RGPOT_LINKCELL_LIBRARY build-linkcell.sh
_stack_neighbour RGPOT_MINIMAGE_LIBRARY build-minimage.sh

# The conda cc rejects a mold linker flag from the global cargo config, so the
# host compiler and cargo come first for these wheels.
_stack_module() {
    local module="$1" src="$2"
    [ -n "$src" ] || return 0
    echo "[stack] building the ${module} Python module from ${src} ..."
    PATH="/usr/bin:$HOME/.cargo/bin:$PATH" CC="${HOST_CC:-cc}" CXX="${HOST_CXX:-c++}" \
        maturin build --release -m "${src}/Cargo.toml" -i "$(command -v python)" \
        -o "$_stack_sources/wheels"
    python -m pip install --no-deps --target "$_stack_sources" \
        "$_stack_sources/wheels/${module}"-*.whl
}
rm -rf "$_stack_sources"
_stack_module anneal "${ANNEAL_SRC:-}"
_stack_module readcon "${READCON_SRC:-}"

export RGPOT_POTSERV_BIN="$STACK_BUILD/CppCore/potserv"
export PYTHONPATH="$_stack_sources:$_stack_site${PYTHONPATH:+:$PYTHONPATH}"

if ! python -c "import rgpot.ase"; then
    echo "[stack] no rgpot package in ${_stack_site}. A build directory that" >&2
    echo "        another command configured lacks it: remove ${STACK_BUILD}" >&2
    echo "        or name another one with RGPOT_BUILD_DIR." >&2
    exit 1
fi
