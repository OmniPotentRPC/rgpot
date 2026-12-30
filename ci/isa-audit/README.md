# Static ISA audit

## What it checks

A binary built on an AVX-512 host, or with a stray `-mavx2` or `-march=native`, dies with SIGILL on a machine that lacks that instruction set. This gate decodes every executable section and rejects an instruction outside the baseline unless the instruction sits in a function the allowlist names for that feature, or in a dispatched clone the gate proves from the binary (see <span class="spurious-link" target="*Dispatched clones">*\*Dispatched clones*</span>).

The baseline is x86-64 on x86<sub>64</sub> files and armv8-a on aarch64 files. `--baseline x86-64-v2` also accepts SSE3, SSSE3, SSE4.1, SSE4.2 and POPCNT. ENDBR (`cet_ibt`) is baseline because it is a NOP on CPUs without CET. TZCNT is baseline for the same reason. Its encoding is `F3 0F BC` (with REX, `F3 48 0F BC`), which is REP BSF. LLVM emits that form for count-trailing-zeros on x86-64 with no `-mbmi` (LLVM D130956 and D132520). It does not trap. `andn` is a different BMI1 encoding and stays above the baseline. `rdssp` and `incssp` (`cet_ss`) are baseline only in unwinder code. On aarch64, hint-space instructions (`bti`, `paciasp`, `autiasp` and the other pointer-authentication hints) are baseline for the same reason: they do not trap on armv8.0. SVE, SVE2, SME, LSE atomics, FCMA, dot-product, I8MM, BF16 and the other named extensions are not baseline. A macOS arm64 Mach-O slice is the exception for `lse` and `rcpc`. Apple Silicon is the only CPU that can load that slice, and both features are architectural there. The compiler lowers C++ atomics to `ldadd` and `ldapr` in ordinary functions, so those two names are baseline for that slice and are printed in the report. An ELF built for armv8-a still treats them as above the baseline. Linux libgcc and Rust compiler-builtins outline LSE behind a runtime check. The helpers `__aarch64_cas*`, `__aarch64_ldadd*`, `__aarch64_swp*`, `__aarch64_ldclr*`, `__aarch64_ldeor*` and `__aarch64_ldset*` are allowed for `lse` with no allowlist entry. The match is anchored at the start of the symbol. An LSE instruction in any other function is still a violation.

There is no emulation. The gate does not run the instructions. Runtime path tests belong in each repository, and per-microarchitecture runs belong on real nodes through EESSI (Dröge et al., Softw. Pract. Exp. 53, 176 (2023), <doi:10.1002/spe.3075>).

## Why the allowlist is per function

A package-level allowlist, as in the EESSI auditor, says that some object in the package may use AVX-512. That does not say which object. A kernel compiled with `-march=native` would pass as long as one dispatched file in the same package was allowed to.

Our dispatched kernels are known functions (Páll and Hess, Comput. Phys. Commun. 184, 2641 (2013), <doi:10.1016/j.cpc.2013.06.003>, is the cluster-pair layout those kernels follow). An above-baseline instruction passes only when the demangled name of the enclosing function matches a regex whose feature list contains that feature. Third-party code that dispatches inside its own binary, and does not expose one symbol per kernel, is allowed by file path. The path and the reason are written in the allowlist. Nothing is skipped silently.

A file with no function symbols fails closed (`no symbols`). Release jobs must audit unstripped artefacts. `.symtab` is used when it contains functions, otherwise `.dynsym`.

## Dispatched clones

`dispatch.py` finds, in a linked x86<sub>64</sub> ELF (`ET_DYN`: a shared library or a PIE), the functions that run only after a CPU check, so a new clone needs no allowlist entry and a renamed one cannot leave a stale entry behind. A function is a dispatched clone for a feature set when all of these hold:

- its symbol is `STB_LOCAL`, no global, weak, ifunc or dynamic symbol points into it, and no relocation targets it (a function pointer in data, `.init_array`, a vtable), so no code outside the file can enter it;
- it has at least one code reference, and every code reference (a call, a jump, a conditional tail jump, or a RIP-relative `lea`) is inside a function symbol with no computed jump;
- on every path from that function's entry to the reference, a conditional branch proved the libgcc CPU-model bits for the features. The bits are read from `__cpu_model` or `__cpu_features2` (direct, through `lea` or through a GOT slot) and tested with `test`, `and`, `not=/=and` (all of a mask), `and=/=cmp`, `bt` or a sign test. An address taken with `lea` is followed through register copies and `cmov`, so a `target_clones` resolver that selects with `cmovne` is understood. A test can sit in a probe the compiler did not inline (`-O0`, `noinline`): a small function called directly counts as a guard for the features in force wherever it returns a value other than a constant zero, following `setcc`, `movzx`, a masked feature bit and per-path constants into `eax`;
- or the reference comes from another dispatched clone, which passes on its own proof (a helper called only from an AVX2 body).

The features allowed in the clone are the proven bits closed under GCC's `-m` implications (`-mavx2` also enables AVX, SSE3 to SSE4.2, POPCNT and XSAVE), plus the VEX FMA and F16C forms GNU as uses inside an AVX-512F body. From GCC 14, as in Clang, `-mavx512vbmi2` and `-mavx512bitalg` also enable AVX512BW. A block that no direct edge reaches, such as a landing pad, starts with nothing proven. A stripped file proves nothing. `tests/test_dispatch.py` checks the bit table and the implications against the installed GCC.

This covers `__builtin_cpu_supports` dispatch and the `target_clones` resolvers GCC emits, optimised or at `-O0`. It does not cover an exported function (any caller may enter it), a guard on a cached flag such as `rgpot::simd::detail::fma_hw_active()`, whose meaning the binary does not show, Clang's `target_clones` (Clang gives the clones global symbols), a probe result kept in a stack slot (Clang at `-O0`), aarch64, or Mach-O. Those still need an allowlist entry. The report lists each proven clone with the features it used and its dispatchers:

``` example
DISPATCHED file symbol [features] via dispatcher
```

`tests/plant.py` overwrites one instruction of a named function with `vzeroupper`, which the audit must then report unless the function is a dispatched clone.

## Running it

Python 3.10 or newer. Dependencies are pinned in `requirements.txt` (iced-x86 for x86<sub>64</sub>, capstone for aarch64 and for Mach-O, pyelftools, cxxfilt). The audit job itself runs on an x86<sub>64</sub> runner and decodes both architectures there.

``` bash
python ci/isa-audit/isa_audit.py PATH --allow rgpot/isa-allow.toml
python ci/isa-audit/isa_audit.py wheel.whl --allow isa-allow.toml --json report.json
```

`PATH` may be an ELF, a Mach-O, a directory, or a `.whl` (unzipped to a temporary directory). A later file with the same bytes is not decoded again. The report counts those duplicates. The text report lists files audited, instructions decoded, per-feature counts inside allowed functions, and one line per violation:

``` example
VIOLATION file symbol address mnemonic feature
```

The process exits 1 when any violation is printed. A Mach-O slice this parser cannot read is printed as `not audited` and fails the run.

## Allowlist

``` toml
baseline = "x86-64"

[[allow]]
symbol = '^hwy::N_AVX3(_ZEN4|_SPR|_DL)?::'
features = ["avx512f", "avx512vl", "avx512dq", "avx512bw", "avx2", "fma", "bmi1", "bmi2", "f16c", "popcnt", "lzcnt"]
reason = "Highway dynamic dispatch target"

[[vendored]]
path = ".*libopenblas.*"
features = ["avx512f", "avx2", "fma"]
reason = "DYNAMIC_ARCH"
```

`symbol` and `path` are Python regular expressions. A pattern matches anywhere in the demangled name, the raw symbol, or the file path. Anchor a pattern with `^` when it must start at the beginning of the name. Feature names are the iced-x86 CPUID names in lower case (`avx512f`, `avx2`, `cmpxchg16b`) or the aarch64 names this tool prints (`sve`, `sve2`, `sme`, `lse`, `fcma`, `dotprod`, `i8mm`, `bf16`). Rust v0 and legacy names and Itanium C++ names are demangled before the match. Crate disambiguators are omitted.

`rgpot/isa-allow.toml` names two kinds of exception that the proof cannot see. Vendored libraries that auditwheel or delocate copy into the wheel (OpenBLAS with `DYNAMIC_ARCH`, libgfortran matmul variants, libgomp, and libquadmath copied in with libgfortran) select kernels inside their own binary. The glibc-gated FMA helpers in `librgpot` (`eam_fma`, `lj_hw`, `morse_hw`, `eam_hw`, `exact_fma_hw`, `r2_hw`, `r2_hw_n`, `accept_row_hw`, `exp2_hw`, `exp_hw_n`, and `morse8_hw`) are compiled with `target("fma")`. That attribute also emits AVX encodings. Each helper is entered only after `rgpot::simd::detail::fma_hw_active()` reports a usable FMA, which also follows glibc's hwcaps mask and `RGPOT_FMA=software`. These helpers are exported, so the dispatch proof cannot cover them. `__builtin_cpu_supports` pulls in GCC's `__cpu_indicator_init`, which reads XCR0 with `xgetbv` and is named for `xsave`. The same allowlist names the minimum-image FMA body `fold_hardware`. Those bodies run only when a usable FMA is reported. The `target("avx2")` Lennard-Jones cluster bodies (`lj_avx2` and the helpers it calls), the AVX2 Cambridge Morse, cluster Lennard-Jones and Gupta bodies, and the `target_clones` clones of `exp_fixed_n` are not named: the gate proves them as dispatched clones. `cpuid_fma_usable` reads XCR0 with `xgetbv` after CPUID reports OSXSAVE, and is named for `xsave` together with `__cpu_indicator_init`. An above-baseline instruction in any other `librgpot` or `_core` function is a violation.

## Calling the workflow from another repository

Pin the reusable workflow by commit SHA. Upload an unstripped artefact from the build job, then:

``` yaml
jobs:
  audit:
    needs: build
    permissions:
      contents: read
    uses: OmniPotentRPC/rgpot/.github/workflows/isa-audit.yml@<commit-sha>
    with:
      artifact-name: unstripped-libs
      allow-file: isa-allow.toml
      baseline: x86-64
```

The script is checked out from the pinned workflow commit. The allowlist is checked out from the caller. Inside rgpot, `isa-audit-selftest.yml` calls `uses: ./.github/workflows/isa-audit.yml` on the fixture that must pass. The negative fixtures (global `-mavx2`, an unlisted target attribute, a stripped object, an `-mbmi` `andn`, an inlined LSE atomic, an unlisted SVE function) are compiled and checked in that same workflow, on `ubuntu-latest` and `ubuntu-24.04-arm`. The arm job also links an outline-atomics shared object and requires the libgcc helper names to pass.

## Self-test

``` bash
bash ci/isa-audit/tests/run_selftest.sh
```
