# C++ API

## C++ API

The C++ API in `include/rgpot/` wraps the C ABI of `rgpot-core` in move-only handles. `rgpot/rgpot.hpp` includes `errors.hpp`, `PotentialHandle.hpp` and `types.hpp`, and `rpc_client.hpp` only when `RGPOT_HAS_RPC` is defined. It does not include `CppCore/rgpot/Potential.hpp`; each potential header (for example `rgpot/LennardJones/LJPot.hpp`) brings in `rgpot::PotentialBase` and `rgpot::Potential`. Most wrapper methods pass the C status code to an internal check that throws `rgpot::Error` for any status other than `RGPOT_SUCCESS`. The exceptions are stated in each entry: `invalidate_hvp` and `reset_hvp_counts` call C functions that return nothing, and the factories and the `InputSpec` and `CalcResult` constructors check nothing. The wrappers call the C functions of `rgpot-core`, which a Meson build links only with `-Dwith_rust_core=true`. Meson defines `RGPOT_HAS_RPC` only when `with_rust_core` is on together with `with_rpc` or `with_rpc_client_only`.

The handles do not convert units. Positions, cell, energy and forces are in the units of the wrapped potential. The built-in potentials use Angstrom, eV and eV/Angstrom (`CppCore/rgpot/units.hpp`).

### include/rgpot/errors.hpp

#### `rgpot::Error`

``` cpp
explicit Error(const std::string &msg,
               rgpot_status_t status = RGPOT_INTERNAL_ERROR);
```

Inputs  
`msg`, the text that `what()` returns, and `status`, the code the C API returned (default `RGPOT_INTERNAL_ERROR`).

Units  
none.

Outputs  
an exception derived from `std::runtime_error`.

Errors  
none; the constructor has no failure path.

#### `rgpot::Error::status`

``` cpp
[[nodiscard]] rgpot_status_t status() const noexcept;
```

Inputs  
none.

Units  
none.

Outputs  
the status the C API returned, so a caller tells `RGPOT_SCC_NOT_CONVERGED` from other failures. An `Error` built without a status holds `RGPOT_INTERNAL_ERROR`.

Errors  
none.

The wrappers build `msg` from a category prefix and the `rgpot_last_error()` text, or "unknown error" when that pointer is NULL. The prefixes are "invalid parameter: " for `RGPOT_INVALID_PARAMETER`, "RPC error: " for `RGPOT_RPC_ERROR`, "buffer size error: " for `RGPOT_BUFFER_SIZE_ERROR`, "SCC not converged: " for `RGPOT_SCC_NOT_CONVERGED`, "no Taylor jet: " for `RGPOT_NO_JET`, "Taylor jet branch: " for `RGPOT_JET_BRANCH`, "Taylor jet domain: " for `RGPOT_JET_DOMAIN`, and "internal error: " for `RGPOT_INTERNAL_ERROR` and any other code. Every category throws the same type, `rgpot::Error`.

### include/rgpot/types.hpp

#### `rgpot::InputSpec`

``` cpp
InputSpec(size_t n_atoms, double *pos, int *atmnrs, double *box);
InputSpec(std::vector<double> &positions, std::vector<int> &atmnrs, double *box);
```

Inputs  
`n_atoms`; `pos` or `positions`, 3\*n doubles, row-major xyz per atom; `atmnrs`, n atomic numbers; `box`, 9 doubles, the cell vectors as rows. The vector overload takes n as `positions.size() / 3`.

Units  
positions and cell in the length unit of the potential (Angstrom for the built-in potentials); atomic numbers and counts have none.

Outputs  
a move-only object holding an `rgpot_force_input_t` with non-owning DLPack tensors over the caller's arrays. The arrays are borrowed, not copied, and must outlive the object. The destructor frees the tensor metadata, not the arrays.

Errors  
none; nothing is checked. The vector overload does not compare `atmnrs.size()` with n. NULL pointers are stored as given and surface as errors from the call that reads them.

#### `rgpot::InputSpec::c_struct`

``` cpp
const rgpot_force_input_t &c_struct() const;
```

Inputs  
none.

Units  
none.

Outputs  
a const reference to the wrapped `rgpot_force_input_t`, valid while the `InputSpec` lives.

Errors  
none.

#### `rgpot::InputSpec::n_atoms`

``` cpp
size_t n_atoms() const;
```

Inputs  
none.

Units  
none.

Outputs  
the atom count given at construction.

Errors  
none.

#### `rgpot::InputSpec::with_stress`

``` cpp
InputSpec &with_stress(bool compute = true) noexcept;
```

Inputs  
`compute`, true to request Cauchy stress; false to keep the force-only path.

Units  
none.

Outputs  
a reference to the input object for setter chaining.

Errors  
none.

#### `rgpot::InputSpec::computes_stress`

``` cpp
bool computes_stress() const noexcept;
```

Inputs  
none.

Units  
none.

Outputs  
true when this input requests Cauchy stress.

Errors  
none.

#### `rgpot::CalcResult`

``` cpp
CalcResult();
```

Inputs  
none.

Units  
none.

Outputs  
a move-only result buffer from `rgpot_force_out_create()`: NULL forces, energy and variance 0.0. The destructor frees the forces tensor with `rgpot_tensor_free` when one was set.

Errors  
none.

#### `rgpot::CalcResult::c_struct`

``` cpp
rgpot_force_out_t &c_struct();
```

Inputs  
none.

Units  
none.

Outputs  
a mutable reference to the wrapped `rgpot_force_out_t`. The `CalcResult` keeps ownership of any forces tensor stored in it.

Errors  
none.

#### `rgpot::CalcResult::energy`

``` cpp
double energy() const;
```

Inputs  
none.

Units  
the energy unit of the potential (eV for the built-in potentials).

Outputs  
the potential energy; 0.0 before a calculation.

Errors  
none.

#### `rgpot::CalcResult::variance`

``` cpp
double variance() const;
```

Inputs  
none.

Units  
as the potential reports it; most potentials leave it at 0.0.

Outputs  
the variance or uncertainty estimate; 0.0 when unused.

Errors  
none.

#### `rgpot::CalcResult::forces_data`

``` cpp
const double *forces_data(size_t &n_elements) const;
```

Inputs  
`n_elements`, an out-parameter.

Units  
forces in the energy-per-length unit of the potential (eV/Angstrom for the built-in potentials).

Outputs  
a pointer to the forces tensor data, 3\*n doubles in row-major `[n, 3]` order, valid while the `CalcResult` lives; `n_elements` is set to the product of the tensor shape. With no forces tensor it returns `nullptr` and sets `n_elements` to 0.

Errors  
none. The pointer is read as CPU memory; the device of the tensor is not checked.

#### `rgpot::CalcResult::forces_vec`

``` cpp
std::vector<double> forces_vec() const;
```

Inputs  
none.

Units  
as `forces_data`.

Outputs  
a copy of the forces, 3\*n doubles row-major; empty when there is no forces tensor.

Errors  
none.

#### `rgpot::CalcResult::has_forces`

``` cpp
bool has_forces() const;
```

Inputs  
none.

Units  
none.

Outputs  
`true` when a forces tensor is set.

Errors  
none.

#### `rgpot::CalcResult::has_stress`

``` cpp
bool has_stress() const noexcept;
```

Inputs  
none.

Units  
none.

Outputs  
true only when all nine stress components were computed.

Errors  
none.

#### `rgpot::CalcResult::stress_struct`

``` cpp
rgpot_stress_out_t &stress_struct();
```

Inputs  
none.

Units  
none.

Outputs  
the stress block that the stress entry points of the C API write. It is created with `struct_size` set, and it is the only place a stress is stored; `rgpot_force_out_t` carries none.

Errors  
none.

#### `rgpot::CalcResult::stress_data`

``` cpp
const double *stress_data() const noexcept;
```

Inputs  
none.

Units  
eV/Angstrom<sup>3</sup> for built-in potentials.

Outputs  
a pointer to nine row-major Cauchy-stress components. Inspect `has_stress()` before using them.

Errors  
none.

### include/rgpot/PotentialHandle.hpp

#### `rgpot::PotentialHandle`

``` cpp
explicit PotentialHandle(rgpot_potential_t *handle);
```

Inputs  
`handle`, a pointer from `rgpot_potential_new` or `rgpot_potential_new_eindir`, or NULL.

Units  
none.

Outputs  
a move-only handle that owns `handle` and passes it to `rgpot_potential_free` on destruction. A moved-from handle holds NULL.

Errors  
none; a NULL `handle` is stored as given.

#### `rgpot::PotentialHandle::from_impl`

``` cpp
template <typename Impl> static PotentialHandle from_impl(Impl &impl);
template <typename Impl>
static PotentialHandle from_impl(Impl &impl, size_t n_atoms,
                                 const int32_t *atomic_numbers,
                                 const double *box_matrix,
                                 const double *bounds_low = nullptr,
                                 const double *bounds_high = nullptr);
```

Inputs  
`impl`, an object with `forceImpl(const rgpot::ForceInput &, rgpot::ForceOut *)`; the caller keeps ownership and must keep it alive while the handle lives. The second overload also takes `n_atoms`, `atomic_numbers` (n values), `box_matrix` (9 doubles) and optional bounds (3\*n doubles each, default -50 and 50 per coordinate when NULL); `rgpot_potential_new_eindir` copies them.

Units  
positions, cell and bounds in the length unit of `impl`.

Outputs  
a handle whose callback calls `impl.forceImpl` and returns the forces as a new owning `[n, 3]` tensor. Each derivative hook of `impl` is registered when this instance sets its `caps()` bit: `hessianVectorImpl` as the analytic Hessian-vector product (`analyticHvp`), `hessianVectorAdImpl` as the dual-number one (`adHvp`), `hessianImpl` as the analytic Hessian (`analyticHessian`) and `hessianAdImpl` as the dual-number one (`adHessian`).

Errors  
throws `std::invalid_argument` when a `caps()` bit is set and `Impl` lacks the matching hook; nothing else is thrown by the factory. When `n_atoms * 3` overflows, or a bound is not finite, the second overload returns a handle holding NULL, and later calls on it throw `rgpot::Error` ("invalid parameter"). At calculation time an exception from `impl.forceImpl` becomes `RGPOT_INTERNAL_ERROR`, or `RGPOT_SCC_NOT_CONVERGED` for `rgpot::SccNotConverged`, and missing positions become `RGPOT_INVALID_PARAMETER`; the calling method throws `rgpot::Error`. The exception's `what()` text is stored with `rgpot_set_last_error`.

The trampoline copies energy, variance and forces from `ForceOut`; it does not pass stress through.

#### `rgpot::PotentialHandle::from_callback`

``` cpp
static PotentialHandle from_callback(rgpot_status_t (*callback)(void *, const rgpot_force_input_t *, rgpot_force_out_t *),
                                     void *user_data, void (*free_fn)(void *) = nullptr);
```

Inputs  
`callback`, a C potential callback; `user_data`, passed to every call; `free_fn`, called with `user_data` when the handle is freed, or `nullptr`.

Units  
those of `callback`.

Outputs  
a handle from `rgpot_potential_new`.

Errors  
none; the result of `rgpot_potential_new` is not checked for NULL. A non-success status from `callback` is thrown as `rgpot::Error` by the method that called it.

#### `rgpot::PotentialHandle::eam_table`

``` cpp
static PotentialHandle eam_table(const std::string &path, int format = RGPOT_EAM_TABLE_AUTO,
                                 bool periodic = true);
```

Inputs  
`path`, a funcfl, setfl or Finnis-Sinclair table; `format`, one of `RGPOT_EAM_TABLE_AUTO`, `RGPOT_EAM_TABLE_FUNCFL`, `RGPOT_EAM_TABLE_SETFL` and `RGPOT_EAM_TABLE_FINNIS_SINCLAIR`; `periodic`, every image inside the cutoff, or a free cluster.

Units  
positions and cell in Angstrom, energy in eV, forces in eV per Angstrom.

Outputs  
a handle from `rgpot_potential_new_eam_table`: the tabulated EAM potential of the Rust core, evaluated in process with no C++ kernel and no engine plugin. The handle needs a build with `with_rust_core`. See [C ABI of rgpot-core](c_abi.md) for what it evaluates.

Errors  
throws `rgpot::Error` with status `RGPOT_INVALID_PARAMETER` and a message starting `invalid parameter: EAM table:` when the core returns NULL: an empty `path`, an unknown `format`, a file that cannot be opened or is not a table of that format. A calculation on a periodic cell with no volume throws the same status from `calculate`.

#### `rgpot::PotentialHandle::calculate`

``` cpp
CalcResult calculate(const InputSpec &input);
```

Inputs  
`input`, the configuration.

Units  
those of the wrapped potential.

Outputs  
a `CalcResult` with energy, variance and the `[n, 3]` forces tensor set by the callback. An `InputSpec` that did not call `with_stress` takes the force-only entry point and never sees a stress; one that did takes `rgpot_potential_calculate_stress`, and `has_stress()` tells whether the potential produced all nine components.

Errors  
throws `rgpot::Error` when `rgpot_potential_calculate` returns a non-success status: a NULL handle gives "invalid parameter", and a failing callback gives the category of its status.

#### `rgpot::PotentialHandle::supports_stress`

``` cpp
[[nodiscard]] bool supports_stress() const;
```

Inputs  
none.

Units  
none.

Outputs  
true when a stress callback is registered on the handle.

Errors  
none.

#### `rgpot::PotentialHandle::set_stress_callback`

``` cpp
void set_stress_callback(rgpot_status_t (*callback)(
    void *, const rgpot_force_input_t *, rgpot_force_out_t *,
    rgpot_stress_out_t *)) const;
```

Inputs  
`callback`, a function that fills the force output and the stress block, or `nullptr` to clear it.

Units  
none.

Outputs  
the callback is stored on the handle. `PotentialHandle::calculate` uses it only for an `InputSpec` that asked for stress; a potential whose `caps().stress` is false registers none.

Errors  
throws `rgpot::Error` for a NULL handle.

#### `rgpot::PotentialHandle::set_neutral`

``` cpp
void set_neutral(bool neutral) const;
```

Inputs  
`neutral`, true when the potential has no charge or spin setting.

Units  
none.

Outputs  
the RPC server of this handle then answers a request that names charge 0 or multiplicity 1. `from_impl` declares it for the types of `hasNoChargeSetting`.

Errors  
throws `rgpot::Error` for a NULL handle.

#### `rgpot::PotentialHandle::hvp`

``` cpp
rgpot_hvp_scheme_t hvp(const InputSpec &input, const double *direction,
                       double *hv_out, double step = 0.0,
                       rgpot_hvp_scheme_t scheme = RGPOT_HVP_AUTO) const;
std::vector<double> hvp(const InputSpec &input,
                        const std::vector<double> &direction,
                        double step = 0.0,
                        rgpot_hvp_scheme_t scheme = RGPOT_HVP_AUTO,
                        rgpot_hvp_scheme_t *scheme_used = nullptr) const;
```

Inputs  
`input`, the geometry; `direction`, 3\*n doubles laid out like the positions; `hv_out`, room for 3\*n doubles that must not overlap `direction`; `step`, the displacement length, where 0 selects `RGPOT_HVP_DEFAULT_STEP`; `scheme`, one of `RGPOT_HVP_AUTO`, `RGPOT_HVP_FORWARD`, `RGPOT_HVP_CENTRAL`, `RGPOT_HVP_ANALYTIC`, `RGPOT_HVP_AD`, `RGPOT_HVP_EXACT`; `scheme_used`, `nullptr` or writable.

Units  
`step` in the length unit of the positions; the product is the Hessian (energy per length squared, eV/Angstrom<sup>2</sup> for the built-in potentials) times `direction`.

Outputs  
the Hessian-vector product, 3\*n doubles: written to `hv_out`, or returned as a new vector by the second overload. The scheme that computed it, from `rgpot_potential_hvp_resolved`, is returned by the first overload and written to a non-null `scheme_used` by the second: `RGPOT_HVP_AUTO` reports `RGPOT_HVP_ANALYTIC` or `RGPOT_HVP_FORWARD`, and `RGPOT_HVP_EXACT` reports `RGPOT_HVP_ANALYTIC` or `RGPOT_HVP_AD`.

Errors  
throws `rgpot::Error` when `rgpot_potential_hvp_resolved` returns a non-success status: NULL pointers, an unknown scheme, a negative or non-finite step, a non-finite direction value, overlapping buffers, `RGPOT_HVP_ANALYTIC` with no analytic callback, `RGPOT_HVP_AD` with no dual-number callback, or `RGPOT_HVP_EXACT` with neither give "invalid parameter"; a failing force callback gives the category of its status. The vector overload throws `rgpot::Error` ("invalid parameter: direction must hold 3 \* n<sub>atoms</sub> values") when `direction.size()` is not 3\*n.

With `RGPOT_HVP_FORWARD`, k products at one geometry make k+1 force calls.

#### `rgpot::PotentialHandle::hessian`

``` cpp
rgpot_hessian_scheme_t hessian(const InputSpec &input, double *hessian_out,
                               rgpot_hessian_scheme_t scheme,
                               double step = 0.0) const;
std::vector<double> hessian(const InputSpec &input,
                            rgpot_hessian_scheme_t scheme, double step = 0.0,
                            rgpot_hessian_scheme_t *scheme_used = nullptr) const;
```

Inputs  
`input`, the geometry; `hessian_out`, room for (3\*n)<sup>2</sup> doubles; `scheme`, one of `RGPOT_HESSIAN_ANALYTIC`, `RGPOT_HESSIAN_AD`, `RGPOT_HESSIAN_EXACT` and `RGPOT_HESSIAN_CENTRAL`, with no default; `step`, the central displacement, where 0 selects `RGPOT_HVP_DEFAULT_STEP`; `scheme_used`, `nullptr` or writable.

Units  
`step` in the length unit of the positions; the Hessian in energy per length squared, eV/Angstrom<sup>2</sup> for the built-in potentials.

Outputs  
the dense Hessian, row-major with coordinate 3i+k for axis k of atom i: written to `hessian_out`, or returned as a new vector by the second overload. The scheme that computed it is returned by the first overload and written to a non-null `scheme_used` by the second; `RGPOT_HESSIAN_EXACT` reports `RGPOT_HESSIAN_ANALYTIC` or `RGPOT_HESSIAN_AD`. `RGPOT_HESSIAN_CENTRAL` makes 6n force calls and writes a symmetric matrix.

Errors  
throws `rgpot::Error` when `rgpot_potential_hessian` returns a non-success status: an unknown scheme, a negative or non-finite step, `RGPOT_HESSIAN_ANALYTIC` with no Hessian callback, `RGPOT_HESSIAN_AD` with no dual-number Hessian callback, or `RGPOT_HESSIAN_EXACT` with neither give "invalid parameter" before any call; a failing force or Hessian callback gives the category of its status.

#### `rgpot::PotentialHandle::hvp_centre`

``` cpp
CalcResult hvp_centre(const InputSpec &input) const;
```

Inputs  
`input`, the geometry.

Units  
those of the wrapped potential.

Outputs  
a `CalcResult` with energy and an owning `[n, 3]` forces tensor, taken from the cached centre when the geometry matches, otherwise from one force call that becomes the cached centre.

Errors  
throws `rgpot::Error` when `rgpot_potential_hvp_centre` returns a non-success status (NULL handle, failing callback).

#### `rgpot::PotentialHandle::set_hvp_callback`

``` cpp
void set_hvp_callback(HessianVectorCallback callback) const;
```

Inputs  
`callback`, an analytic Hessian-vector product called with the handle's `user_data`, or `nullptr` to clear it.

Units  
those of the wrapped potential.

Outputs  
none.

Errors  
throws `rgpot::Error` ("invalid parameter") when the handle is NULL.

#### `rgpot::PotentialHandle::set_ad_hvp_callback`

``` cpp
void set_ad_hvp_callback(HessianVectorCallback callback) const;
```

Inputs  
`callback`, a dual-number Hessian-vector product called with the handle's `user_data`, or `nullptr` to clear it.

Units  
those of the wrapped potential.

Outputs  
none; `RGPOT_HVP_AD` calls it, and `RGPOT_HVP_EXACT` when no analytic product is registered.

Errors  
throws `rgpot::Error` ("invalid parameter") when the handle is NULL.

#### `rgpot::PotentialHandle::set_hessian_callback`

``` cpp
void set_hessian_callback(HessianCallback callback) const;
```

Inputs  
`callback`, an analytic dense Hessian called with the handle's `user_data`, or `nullptr` to clear it.

Units  
those of the wrapped potential.

Outputs  
none; `RGPOT_HESSIAN_ANALYTIC` and `RGPOT_HESSIAN_EXACT` call it.

Errors  
throws `rgpot::Error` ("invalid parameter") when the handle is NULL.

#### `rgpot::PotentialHandle::set_ad_hessian_callback`

``` cpp
void set_ad_hessian_callback(HessianCallback callback) const;
```

Inputs  
`callback`, a dual-number dense Hessian called with the handle's `user_data`, or `nullptr` to clear it.

Units  
those of the wrapped potential.

Outputs  
none; `RGPOT_HESSIAN_AD` calls it, and `RGPOT_HESSIAN_EXACT` when no analytic Hessian is registered.

Errors  
throws `rgpot::Error` ("invalid parameter") when the handle is NULL.

#### `rgpot::PotentialHandle::derivative_caps`

``` cpp
rgpot_derivative_caps_t derivative_caps() const;
```

Inputs  
none.

Units  
none.

Outputs  
an `rgpot_derivative_caps_t` from `rgpot_potential_derivative_caps`: which analytic, dual-number and finite-difference schemes the handle has for products and Hessians, and the force calls of the differenced ones.

Errors  
throws `rgpot::Error` ("invalid parameter") when the handle is NULL.

#### `rgpot::PotentialHandle::derivative_counts`

``` cpp
rgpot_derivative_counts_t derivative_counts() const;
```

Inputs  
none.

Units  
none.

Outputs  
an `rgpot_derivative_counts_t` with the products and Hessians each scheme answered, and the force calls of central Hessians, since creation or the last `reset_hvp_counts`.

Errors  
throws `rgpot::Error` ("invalid parameter") when the handle is NULL.

#### `rgpot::PotentialHandle::invalidate_hvp`

``` cpp
void invalidate_hvp() const;
```

Inputs  
none.

Units  
none.

Outputs  
none; drops the cached centre.

Errors  
none; a NULL handle is a no-op.

Call it after changing the state behind the potential at a fixed geometry, because the centre is keyed on positions, atomic numbers and cell only.

#### `rgpot::PotentialHandle::hvp_counts`

``` cpp
rgpot_hvp_counts_t hvp_counts() const;
```

Inputs  
none.

Units  
none.

Outputs  
an `rgpot_hvp_counts_t` with `products`, `force_calls`, `centre_reused` and `analytic` since creation or the last reset.

Errors  
throws `rgpot::Error` ("invalid parameter") when the handle is NULL.

#### `rgpot::PotentialHandle::reset_hvp_counts`

``` cpp
void reset_hvp_counts() const;
```

Inputs  
none.

Units  
none.

Outputs  
none; zeroes the counters, those of `derivative_counts` included, and keeps the cached centre.

Errors  
none; a NULL handle is a no-op.

#### `rgpot::PotentialHandle::set_fused_settings`

``` cpp
void set_fused_settings(const FusedSettingsSpec &spec) const;
```

Inputs  
`spec`, the settings of the engine that change its answer at a fixed geometry.

Units  
`charge` in elementary charges, `electronicTemperature` in kelvin.

Outputs  
none; the settings key the fused cache of the handle (see the C ABI reference). A request under other settings runs the engine even at positions whose outcome, a failure included, is stored. A failed energy is not retried at the same bits, so a warm-start retry after a failure needs a changed setting.

Errors  
throws `rgpot::Error` when the core refuses the settings.

#### `rgpot::PotentialHandle::sync_fused_settings`

``` cpp
template <ProvidesFusedSettings Impl>
void sync_fused_settings(const Impl &impl) const;
```

Inputs  
`impl`, an object whose `fusedSettings()` returns a `FusedSettingsSpec`.

Units  
as `set_fused_settings`.

Outputs  
none; installs `impl.fusedSettings()`. `from_impl` does this once for an `Impl` that has `fusedSettings()` (`XTBPot` and `XTBDlopen` do). After a setter of the potential, such as `XTBPot::setMaxIterations`, call it: the changed setting is a new key. Without the call the handle keeps returning the stored failure.

Errors  
throws `rgpot::Error` when the core refuses the settings.

#### `rgpot::PotentialHandle::fused_error_kind`

``` cpp
[[nodiscard]] rgpot_fused_error_kind_t fused_error_kind() const;
```

Inputs  
none.

Units  
none.

Outputs  
the kind of the failure the fused cache stores, `RGPOT_FUSED_SCC_NOT_CONVERGED`, `RGPOT_FUSED_ENGINE_FAILED` or `RGPOT_FUSED_INVALID_RESULT`, or `RGPOT_FUSED_OK` when it stores none.

Errors  
none.

An `Impl` whose `forceImpl` throws `rgpot::SccNotConverged` has the failure typed: the trampoline stores the message with `rgpot_set_last_error` and returns `RGPOT_SCC_NOT_CONVERGED`. Another `std::exception` returns `RGPOT_INTERNAL_ERROR` with its `what()`. `rgpot::HessianVectorCache` is the same cache for potentials used without the Rust core: it stores the exception a force call threw and throws it again, the same type and message, for the same bits and settings.

#### `rgpot::PotentialHandle::raw`

``` cpp
rgpot_potential_t *raw() const;
```

Inputs  
none.

Units  
none.

Outputs  
the owned `rgpot_potential_t` pointer, NULL after a move; the handle keeps ownership.

Errors  
none.

### include/rgpot/rpc<sub>client</sub>.hpp

The class is declared only when `RGPOT_HAS_RPC` is defined.

#### `rgpot::RpcClient`

``` cpp
RpcClient(const std::string &host, uint16_t port);
```

Inputs  
`host`, a host name or IP address; `port`, the TCP port of an rgpot server.

Units  
none.

Outputs  
a move-only client from `rgpot_rpc_client_new`; the destructor calls `rgpot_rpc_client_free`. The first `calculate` opens the connection and later calls use it again.

Errors  
throws `rgpot::Error` when `rgpot_rpc_client_new` returns NULL; the message is the `rgpot_last_error()` text without a category prefix, or "failed to create RPC client" when that pointer is NULL.

#### `rgpot::RpcClient::calculate`

``` cpp
CalcResult calculate(const InputSpec &input);
```

Inputs  
`input`, the configuration sent to the server.

Units  
those of the potential on the server.

Outputs  
a `CalcResult` with energy, variance and forces from the server.

Errors  
throws `rgpot::Error` when `rgpot_rpc_calculate` returns a non-success status, for example "RPC error" on a transport or server failure.

#### `rgpot::RpcClient::engine_message`

``` cpp
static std::string engine_message(std::size_t geometry = 0);
```

Inputs  
`geometry`, the index of the configuration in a batch, and 0 for a single calculation.

Units  
none.

Outputs  
what an engine library said with a result of the last calculation that this thread made through an `RpcClient`, one line `<engine>: <message>` for each message. It is empty when the engine said nothing, when the server predates the field, after a calculation that failed and for an index out of range.

Errors  
none.

#### `rgpot::RpcClient::calculate_batch`

``` cpp
std::vector<CalcResult> calculate_batch(const std::vector<InputSpec> &inputs);
```

Inputs  
`inputs`, the configurations, which may differ in size.

Units  
those of the potential on the server.

Outputs  
one `CalcResult` for each input, equal to that of `calculate` and in the same order. Many cheap configurations pay for one round trip.

Errors  
throws `rgpot::Error` when `rgpot_rpc_calculate_batch` returns a non-success status. The message names the first configuration that failed, counted from 0.

#### `rgpot::RpcClient::calculate_hvp_batch`

``` cpp
std::vector<double> calculate_hvp_batch(const std::vector<InputSpec> &inputs,
                                        const std::vector<double> &directions);
```

Inputs  
`inputs`, one configuration for each product; `directions`, one direction for each input, one after the other, with three values for each atom.

Units  
energy Hessian times direction in the units of the server's potential.

Outputs  
the analytic products, in the order of `directions`.

Errors  
throws `rgpot::Error` when the sizes disagree, or when `rgpot_rpc_calculate_hvp_batch` returns a non-success status, for example because the potential offers no analytic product.

#### `rgpot::RpcClient::select_orbitals`

``` cpp
void select_orbitals(std::int64_t key);
```

Inputs  
`key`, a signed image or bead identifier.

Units  
none.

Outputs  
none; following calls, Hessian-vector products included, carry the key.

Errors  
throws `rgpot::Error` when `rgpot_rpc_client_select_orbitals` returns a non-success status.

### CppCore/rgpot/Potential.hpp: rgpot::PotentialBase

#### `rgpot::PotentialBase`

``` cpp
explicit PotentialBase(PotType inp_type);
```

Inputs  
`inp_type`, the `PotType` of the potential.

Units  
none.

Outputs  
the abstract base of every potential. Its pure virtual `operator()` takes positions (n x 3 `AtomMatrix`), atomic numbers and a 3 x 3 cell, and returns energy, forces (n x 3) and variance.

Errors  
none.

#### `rgpot::PotentialBase::caps`

``` cpp
[[nodiscard]] virtual PotCaps caps() const noexcept;
```

Inputs  
none.

Units  
none.

Outputs  
a `PotCaps` with the reentrancy, per-image, batched, periodic, group-collective, stress, analytic-HVP, analytic-Hessian, dual-number Hessian and dual-number HVP flags; the default is a value-initialised `PotCaps` (`SharedInstance`, periodic, nothing else set).

Errors  
none; the method is `noexcept`.

#### `rgpot::PotentialBase::hessianVectorImpl`

``` cpp
virtual void hessianVectorImpl(const ForceInput &, const double *,
                               double *) const;
```

Inputs  
`in` and `direction`, with `3 * in.nAtoms` Cartesian entries.

Units  
the energy Hessian times a direction, so eV/Angstrom when the coordinates and direction are in Angstrom.

Outputs  
`product` receives `H direction`.

Errors  
the base throws `std::runtime_error`. Potentials whose `caps().analyticHvp` is true override this method.

#### `rgpot::PotentialBase::hessianImpl`

``` cpp
virtual void hessianImpl(const ForceInput &, double *) const;
```

Inputs  
`in`, a geometry of `in.nAtoms` atoms.

Units  
the energy Hessian, eV/Angstrom<sup>2</sup> when the coordinates are in Angstrom.

Outputs  
`hessian` receives the dense `3 * in.nAtoms` by `3 * in.nAtoms` matrix, row-major, with coordinate `3 * i + k` for axis `k` of atom `i`. It is written symmetric.

Errors  
the base throws `std::runtime_error`. Potentials whose `caps().analyticHessian` is true override this method.

#### `rgpot::PotentialBase::hessianAdImpl`

``` cpp
virtual void hessianAdImpl(const ForceInput &, double *) const;
```

Inputs  
as for `hessianImpl`.

Units  
as for `hessianImpl`.

Outputs  
the dense Hessian of `hessianImpl`, computed by evaluating the energy kernel on dual numbers instead of from closed-form derivatives.

Errors  
the base throws `std::runtime_error`. Potentials whose `caps().adHessian` is true override this method.

#### `rgpot::PotentialBase::hessianVectorAdImpl`

``` cpp
virtual void hessianVectorAdImpl(const ForceInput &, const double *,
                                 double *) const;
```

Inputs  
as for `hessianVectorImpl`.

Units  
as for `hessianVectorImpl`.

Outputs  
`product` receives `H direction`, computed by evaluating the energy kernel on dual numbers.

Errors  
the base throws `std::runtime_error`. Potentials whose `caps().adHvp` is true override this method.

#### `rgpot::PotentialBase::forceBatch`

``` cpp
virtual void forceBatch(const ForceBatch & /*batch*/);
```

Inputs  
a `ForceBatch` of independent systems.

Units  
none in the base.

Outputs  
none in the base; `rgpot::Potential::forceBatch` overrides it.

Errors  
the base implementation throws `std::runtime_error` ("PotentialBase::forceBatch called directly").

#### `rgpot::PotentialBase::paramsKey`

``` cpp
[[nodiscard]] virtual uint64_t paramsKey() const noexcept;
```

Inputs  
none.

Units  
none.

Outputs  
a 64-bit fingerprint of the parameter set, mixed into the result-cache key; the default is 0.

Errors  
none; the method is `noexcept`.

#### `rgpot::PotentialBase::setCache`

``` cpp
virtual void setCache(rgpot::cache::PotentialCache * /*c*/);
```

Inputs  
a `rgpot::cache::PotentialCache` pointer.

Units  
none.

Outputs  
none in the base; `rgpot::Potential::setCache` overrides it.

Errors  
the base implementation throws `std::runtime_error` ("PotentialBase::setCache called directly").

Declared only when `RGPOT_HAS_CACHE` is defined.

#### `rgpot::PotentialBase::getType`

``` cpp
[[nodiscard]] PotType getType() const;
```

Inputs  
none.

Units  
none.

Outputs  
the `PotType` given at construction.

Errors  
none.

### CppCore/rgpot/Potential.hpp: rgpot::Potential

#### `rgpot::Potential`

Inputs  
the template argument `Derived`, the concrete potential; the constructor is inherited from `PotentialBase` and takes a `PotType`.

Units  
those of `Derived`; the built-in potentials use Angstrom, eV and eV/Angstrom.

Outputs  
a CRTP base whose `operator()` flattens the positions and cell, calls `forceImpl` with zeroed outputs, counts the force call, and returns energy, forces (n x 3) and variance. With `RGPOT_HAS_CACHE` and a cache set, `operator()` returns a cached result when the key matches.

Errors  
`operator()` propagates any exception from `forceImpl`.

#### `rgpot::Potential::forceImpl`

``` cpp
virtual void forceImpl(const ForceInput &in, ForceOut *out) const = 0;
```

Inputs  
`in.nAtoms`; `in.pos`, 3\*n doubles row-major; `in.atmnrs`, n atomic numbers; `in.box`, 9 doubles, cell vectors as rows.

Units  
those of `Derived`; built-in potentials take Angstrom and write eV, eV/Angstrom and, for stress, eV/Angstrom<sup>3</sup>.

Outputs  
`out->F`, 3\*n force doubles row-major; `out->energy`; `out->variance`; `out->stress`, 9 doubles row-major xx..zz; `out->has_stress`, 0 when no stress was computed. `operator()` and `forceBatch` pass `out` zeroed.

Errors  
defined by each potential; an override may throw with `out` partly written.

#### `rgpot::Potential::forceBatchImpl`

``` cpp
virtual void forceBatchImpl(const ForceBatch &batch) const;
```

Inputs  
`batch`, `batch.nSystems` systems with parallel arrays `batch.in` and `batch.out`.

Units  
as `forceImpl`.

Outputs  
fills `batch.out[i]` from `batch.in[i]` for every i. The default calls `forceImpl` once per system. A potential whose `caps().reentrancy` is `Reentrancy::SharedInstance`, and whose caps do not set `perImageInstances` or `groupCollective`, spreads those systems across the threads `OMP_NUM_THREADS` requests when `teamSize` would leave every system on one thread. The counts are the potential's `kTeamMinAtoms` and `kTeamFrom`, or `rgpot::kTeamMinAtoms` when it publishes neither, and a call already inside a team does not spread. One requested thread, one system, or any system that would open a team keeps the serial loop, so that system can take the team itself. Each system is evaluated whole, and the bits match that loop. Any other potential keeps the serial loop, so per-instance scratch is not shared.

Errors  
the default propagates an exception from `forceImpl`. When several slices run, the exception from the lowest numbered slice is the one rethrown, after the team joins.

An override must treat the systems as independent and set `caps().batched`.

#### `rgpot::Potential::forceBatch`

``` cpp
void forceBatch(const ForceBatch &batch) override;
```

Inputs  
`batch`; each `batch.out[i].F` must have room for 3 \* `batch.in[i].nAtoms` doubles.

Units  
as `forceImpl`.

Outputs  
`batch.out[i]` for every system. Every slot is zeroed first. With `RGPOT_HAS_CACHE` and a cache set, hits are served from the cache and only the misses reach `forceBatchImpl`. The lookup and the miss batch are built on the calling thread.

Errors  
propagates any exception from `forceBatchImpl`; the slots stay zeroed or partly written.

#### `rgpot::Potential::setCache`

``` cpp
void setCache(rgpot::cache::PotentialCache *c) override;
```

Inputs  
`c`, a `rgpot::cache::PotentialCache` pointer, or `nullptr` to stop caching.

Units  
none.

Outputs  
none; stores `c` for `operator()` and `forceBatch`. The caller keeps ownership.

Errors  
none.

Declared only when `RGPOT_HAS_CACHE` is defined.

### CppCore/rgpot/ForceStructs.hpp

#### `rgpot::ForceInput`

Inputs  
filled by aggregate initialisation. `nAtoms` (`size_t`), the atom count n; `pos` (`const double *`), 3\*n positions, row-major xyz per atom; `atmnrs` (`const int *`), n atomic numbers; `box` (`const double *`), 9 doubles, the three cell vectors as rows (ax ay az bx by bz cx cy cz); `compute_stress` (`bool`, default false), true asks for the Cauchy stress.

Units  
`pos` and `box` in the length unit of the potential (Angstrom for the built-in potentials); `nAtoms` and `atmnrs` have none.

Outputs  
none; the struct borrows the caller's arrays and owns nothing.

Errors  
none; the struct is plain data and nothing is checked.

#### `rgpot::ForceOut`

Inputs  
`F` (`double *`), a caller-owned buffer with room for 3\*n doubles.

Units  
`F` in the force unit of the potential (eV/Angstrom for the built-in potentials); `energy` in its energy unit (eV); `stress` in energy per length cubed (eV/Angstrom<sup>3</sup>); `variance` as the potential reports it.

Outputs  
`F`, 3\*n forces row-major like the positions; `energy` (`double`); `variance` (`double`), 0 when unused; `stress` (`double[9]`), the Cauchy stress row-major xx xy xz yx yy yz zx zy zz; `has_stress` (`int`), 0 when the potential did not compute stress.

Errors  
none; the struct is plain data.

Potentials that write stress set `caps().stress`.

#### `rgpot::ForceBatch`

Inputs  
`nSystems` (`size_t`), the number of systems; `in` (`const ForceInput *`), `nSystems` inputs; `out` (`ForceOut *`), `nSystems` result slots, where `out[i]` belongs to `in[i]` and `out[i].F` has room for 3 \* `in[i].nAtoms` doubles.

Units  
as `ForceInput` and `ForceOut`.

Outputs  
none; the caller owns both arrays and every buffer they point at.

Errors  
none; the struct is plain data.

The systems are independent: each has its own atom count, cell and species.

### CppCore/rgpot/stress.hpp

#### `rgpot::StressAccumulator`

Inputs  
`in`, the force call; `out`, the result slot the call will fill; `compatible_request` (`bool`, default false), the legacy config switch of Sutton-Chen, tabulated EAM and MEAM.

Units  
the published tensor is eV/Angstrom<sup>3</sup> when the potential uses those units. The six Voigt slots are xx, yy, zz, yz, xz, xy.

Outputs  
nothing until `publish`. A disabled accumulator leaves `out->has_stress` at 0 and the nine stress slots at 0. `data` is null unless `in.compute_stress` or `compatible_request` is set. `publish` writes sigma = (1/V) dE/dε when the cell volume is positive.

Errors  
none. A null or singular cell leaves `has_stress` clear.

Kernel authors accumulate with `pair`, `bond` or `cartesian`, then call `publish`. A force-only call does none of that work.

### CppCore/rgpot/pot<sub>caps</sub>.hpp

#### `rgpot::Reentrancy`

Inputs  
none; an `enum class` with `uint8_t` storage.

Units  
none.

Outputs  
one of three values: `SharedInstance`, one instance may be called from many threads at once; `PerInstance`, concurrent evaluation needs one instance per thread; `ProcessSerial`, all evaluations in the process must be serialised, whatever the instance count.

Errors  
none.

#### `rgpot::PotCaps`

Inputs  
none; a struct of fields with default member initialisers.

Units  
none.

Outputs  
`reentrancy` (`Reentrancy`, default `SharedInstance`); `perImageInstances` (`bool`, default false), callers should clone one instance per NEB image; `batched` (`bool`, default false), the potential overrides `forceBatchImpl`; `periodic` (`bool`, default true), the kernel supports periodic boundaries; `groupCollective` (`bool`, default false), every rank of a calculator group enters each force call together, so the result cache decides hit or miss jointly over the group; `stress` (`bool`, default false), `forceImpl` writes the Cauchy stress for a positive cell volume.

Errors  
none.

`rgpot::PotentialBase::caps` returns this struct.

### CppCore/rgpot/pot<sub>types</sub>.hpp

#### `rgpot::PotType`

Inputs  
none; an `enum class` with one enumerator per potential kind.

Units  
none.

Outputs  
`UNKNOWN` (0), `CuH2`, `LJ`, `XTB`, `TBLite`, `Metatomic`, `NWChem`, `CPMD`, `Morse`, `LJCluster`, `ZBL`, `SWSi`, `EDIP`, `LenoskySi`, `TersoffSi`, `EAMAl`, `FeHe`, `WaterH`, `D3`, `D4`, `Expr`, `Uma`, `Skala`, `MOPAC`, `EMT`, `EAMCell`, `TIP4P`, `SPCE`, `TIP4PPt`, `IPI`, `SuttonChen`, `SWSi1985`, `EAMTable`, `Lammps`, `Gromacs`, `OpenMM`, `CP2K`, `LrCoulomb`, `LrDispersion`, `LrNlh`, `LrSum`, `Eckart`, `MullerBrown`, `ModifiedMullerBrown`, `LepsHH2`, `LepsHCl2`, `LepsFH2`, `DoubleWell`, `CoupledProtonWell`, `CBE`, `D2`, `D2Cpmd`, numbered in that order. `MEAM`, `ORCA`, `Engine` and `ORCAC` follow `D2Cpmd`, `LepsCollinear` follows `ORCAC`, `QMC` follows `LepsCollinear`, `Buckingham` follows `QMC`, `Born` follows `Buckingham`, `Mie` follows `Born`, `StillingerWeber` follows `Mie`, `GPR` follows `StillingerWeber`, and `QSC` follows `GPR`.

Errors  
none.

Every enumerator is declared in every build; whether the potential behind it is compiled depends on the Meson options. The value is part of the result-cache key, and `rgpot::PotentialBase::getType` returns it. The function `hasNoChargeSetting` beside it is true for a type that is a fixed function of the positions, such as `LJ` or `EAMTable`. It is false for a type that reads a charge or a multiplicity, and for one that holds another potential or program, such as `LrSum`, `Expr`, `Engine` or `IPI`.

### CppCore/rgpot/CalculatorGroup.hpp

A calculator is one independent evaluation, such as a NEB image or a dimer end; the ranks of one calculator share a subcommunicator. `librgpot` never links MPI. The MPI side is `librgpot_mpi`, which `bindCalculators` and `calculatorsUseMpi` load with `dlopen` on first use (Meson option `-Dwith_mpi=enabled`). Until that library is loaded, every function below behaves as a process of one calculator with one rank. Running under MPI is described in [MPI](mpi.md).

#### `rgpot::CalculatorGroup`

Inputs  
none; a struct of four `int` fields.

Units  
none.

Outputs  
`index` (default 0), the calculator this rank belongs to, or -1 when the bind was refused; `ranks` (default 1), ranks per calculator; `rank_in_group` (default 0), this rank within its calculator; `world_size` (default 1), the size of `MPI_COMM_WORLD`.

Errors  
none.

#### `rgpot::addCalculatorHook`

``` cpp
void addCalculatorHook(CalculatorHook hook);
```

Inputs  
`hook`, a function `int (*)(int ranks_per_calculator)` that returns the group index or -1 to refuse the bind.

Units  
none.

Outputs  
none; `hook` is called on every rank from each later `bindCalculators` that performs a bind. A hook already registered is not added twice.

Errors  
none; a null `hook` is ignored.

#### `rgpot::bindCalculators`

``` cpp
CalculatorGroup bindCalculators(int ranks_per_calculator);
```

Inputs  
`ranks_per_calculator`; 0 or less means one calculator for the whole world.

Units  
none.

Outputs  
the `CalculatorGroup` of this rank, also kept for `thisCalculator`. With `librgpot_mpi` loaded it is collective on `MPI_COMM_WORLD`, calls `MPI_Init` when MPI is not up yet, and splits the world. Without it, 1 or 0 or less gives index 0 with one rank, and any other value gives index -1. Registered hooks and communicator adopters are then called; a negative result from any of them sets index to -1.

Errors  
no exception; failure is reported as index -1. Index is -1 when the world size is not a multiple of `ranks_per_calculator` or is smaller than it, and when a hook or adopter refuses. After a bind, a call whose argument equals the stored ranks per calculator returns the stored group. Any other argument returns a group with index -1 and leaves the stored group unchanged. An argument of 0 or less is compared as its resolved value (the world size, or 1 without MPI), so repeating `bindCalculators(0)` returns the stored group.

#### `rgpot::thisCalculator`

``` cpp
const CalculatorGroup &thisCalculator();
```

Inputs  
none.

Units  
none.

Outputs  
the group stored by the last bind; a default `CalculatorGroup` (index 0, one rank, world size 1) before any bind.

Errors  
none.

#### `rgpot::calculatorComm`

``` cpp
int calculatorComm(void *comm_out, std::size_t comm_bytes);
```

Inputs  
`comm_out`, storage for an `MPI_Comm`; `comm_bytes`, `sizeof(MPI_Comm)` on the caller.

Units  
none.

Outputs  
1 after copying the calculator's communicator into `*comm_out`; 0 otherwise.

Errors  
none; returns 0 without `librgpot_mpi`, without a split, for a null `comm_out`, or when `comm_bytes` differs from the library's `sizeof(MPI_Comm)`.

#### `rgpot::adoptCalculatorComm`

``` cpp
int adoptCalculatorComm(CalculatorCommAdopter callback);
```

Inputs  
`callback`, a function `int (*)(const void *, std::size_t, int)` that receives the address and byte size of the calculator's `MPI_Comm`, then the ranks per calculator; it must borrow the handle and not free it.

Units  
none.

Outputs  
the result of `callback`.

Errors  
none; returns -1 without `librgpot_mpi`, for a null `callback`, before a bind, after a refused bind, or without a communicator.

#### `rgpot::addCalculatorCommAdopter`

``` cpp
bool addCalculatorCommAdopter(CalculatorCommAdopter callback);
```

Inputs  
`callback`, as for `adoptCalculatorComm`; its code must stay loaded for the life of the process.

Units  
none.

Outputs  
`true` when registered. Before a bind the callback is queued for `bindCalculators`; after a bind it is called at once with the existing communicator. A callback already registered is not added twice.

Errors  
no exception; returns `false` for a null `callback` or after a refused bind. When the immediate call after a bind returns a value other than the group index, the stored index becomes -1 and the result is `false`.

Every rank must register the same callbacks in the same order. Registration does not load MPI.

#### `rgpot::calculatorsUseMpi`

``` cpp
int calculatorsUseMpi();
```

Inputs  
none.

Units  
none.

Outputs  
1 when `librgpot_mpi` is loaded (it loads it if needed) and `MPI_Initialized` reports MPI up; else 0.

Errors  
none; a failed load returns 0, with the reason in `calculatorMpiLoadError`.

#### `rgpot::loadCalculatorMpi`

``` cpp
int loadCalculatorMpi(const char *path = nullptr);
```

Inputs  
`path`, the library file to open, or `nullptr` (or an empty string) to try in order: the `RGPOT_MPI_LIBRARY` environment variable, `librgpot_mpi.so.3` (`librgpot_mpi.3.dylib` on macOS) in the directory of `librgpot`, then that name through the dynamic linker's search path.

Units  
none.

Outputs  
1 when the MPI side is available, also when it was loaded already; else 0. The library stays loaded for the life of the process.

Errors  
none thrown; returns 0 when no candidate opens, lacks the `rgpot_mpi_api_v1` symbol, or has an incompatible ABI version, and on Windows. The reason is kept for `calculatorMpiLoadError`.

#### `rgpot::calculatorMpiLoaded`

``` cpp
int calculatorMpiLoaded();
```

Inputs  
none.

Units  
none.

Outputs  
1 once `librgpot_mpi` is loaded in this process, else 0.

Errors  
none.

#### `rgpot::calculatorMpiLoadError`

``` cpp
std::string calculatorMpiLoadError();
```

Inputs  
none.

Units  
none.

Outputs  
the reason the last `loadCalculatorMpi` failed; empty after a success or before any attempt.

Errors  
none.

#### `rgpot::calculatorWorldSize`

``` cpp
int calculatorWorldSize();
```

Inputs  
none.

Units  
none.

Outputs  
the `MPI_COMM_WORLD` size recorded by `bindCalculators`, also after a refused split; 1 before a bind.

Errors  
none.

#### `rgpot::calculatorCount`

``` cpp
int calculatorCount();
```

Inputs  
none.

Units  
none.

Outputs  
the number of calculators, world size divided by ranks per calculator; 1 before a bind and after a refused one.

Errors  
none.

#### `rgpot::shareFromCalculator`

``` cpp
int shareFromCalculator(int owner, void *data, std::size_t bytes);
```

Inputs  
`owner`, a calculator index from 0 to `calculatorCount()` - 1; `data`, `bytes` bytes, read on the first rank of `owner` and written on every other rank.

Units  
none; the data is copied as raw bytes.

Outputs  
1 once every rank of `MPI_COMM_WORLD` holds the bytes of `owner`; 0 otherwise. With more than one rank it is collective on `MPI_COMM_WORLD`.

Errors  
returns 0 without `librgpot_mpi`, before a bind, after a refused bind, for a null `data` with nonzero `bytes`, or for an out-of-range `owner` in a single process. With more than one rank, when any rank has one of those problems or the ranks disagree on `owner` or `bytes`, every rank prints the reason to stderr and `MPI_Abort(MPI_COMM_WORLD, 1)` runs.

#### `rgpot::finalizeMpiAtExit`

``` cpp
void finalizeMpiAtExit();
```

Inputs  
none.

Units  
none.

Outputs  
none; registers, once per process, an exit handler. The handler calls `MPI_Abort(MPI_COMM_WORLD, 1)` when `abortMpiAtExit` was called, otherwise `MPI_Finalize` when `bindCalculators` called `MPI_Init` and MPI is not yet finalized.

Errors  
none; a no-op without `librgpot_mpi`.

#### `rgpot::abortMpiAtExit`

``` cpp
void abortMpiAtExit();
```

Inputs  
none.

Units  
none.

Outputs  
none; sets a process-wide flag that the `finalizeMpiAtExit` handler reads.

Errors  
none; harmless without MPI.

A backend calls it before throwing out of a failed engine call, so the other ranks are not left waiting in a collective.

#### `rgpot::mpiAbortRequested`

``` cpp
bool mpiAbortRequested();
```

Inputs  
none.

Units  
none.

Outputs  
`true` once `abortMpiAtExit` was called in this process.

Errors  
none.

#### `rgpot::calculatorAgree`

``` cpp
int calculatorAgree(unsigned char *flags, std::size_t n);
```

Inputs  
`flags`, `n` bytes, each read as a boolean; every rank of the calculator must pass the same `n`.

Units  
none.

Outputs  
1 after replacing `flags` in place with their logical AND over the ranks of this calculator; 0 with `flags` untouched. It is collective on the calculator's communicator; other calculators take no part.

Errors  
none; returns 0 without `librgpot_mpi`, when MPI is not initialized or already finalized, before a split, after a refused bind, or for a calculator of one rank.

#### `rgpot::publishCalculatorError`

``` cpp
void publishCalculatorError(const std::string &message);
```

Inputs  
`message`, empty for success; every rank of the calculator calls it at the end of a `groupCollective` force call.

Units  
none.

Outputs  
none when no rank has a message.

Errors  
when any rank has a message, every message (at most 512 bytes each) is printed to stderr on every rank of the calculator and `MPI_Abort(MPI_COMM_WORLD, 1)` runs. Without a split, or for a calculator of one rank, a non-empty message prints and aborts. A rank with a message that waits more than 10 seconds for the exchange aborts on its own. Without `librgpot_mpi`, or when MPI is not initialized, it returns and the caller's exception carries the message.

### Example

The build in this tree is configured with `with_rust_core` off, so the `rgpot-core` symbols that the handles call are not linked; the example is only compiled.

``` cpp
#include <cstdio>

#include "rgpot/LennardJones/LJPot.hpp"
#include "rgpot/rgpot.hpp"

int main() {
  rgpot::LJPot lj;
  auto pot = rgpot::PotentialHandle::from_impl(lj);

  double pos[] = {0, 0, 0, 1.1, 0, 0};
  int atm[] = {1, 1};
  double box[] = {10, 0, 0, 0, 10, 0, 0, 0, 10};
  rgpot::InputSpec input(2, pos, atm, box);

  try {
    rgpot::CalcResult result = pot.calculate(input);
    std::vector<double> forces = result.forces_vec();
    std::printf("E = %.6f, Fx0 = %.6f\n", result.energy(), forces[0]);
  } catch (const rgpot::Error &e) {
    std::printf("%s\n", e.what());
    return 1;
  }
  return 0;
}
```
