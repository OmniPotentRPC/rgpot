// MIT License
// Copyright 2023--present rgpot developers

#include "rgpot/MetatomicPot/MetatomicPot.hpp"
#include "rgpot/MetatomicPot/ForceVariance.hpp"
#include "rgpot/FileRecord.hpp"
#include "rgpot/ParamHash.hpp"
#include "rgpot/nlist/Coincident.hpp"
#include "rgpot/nlist/NeighbourList.hpp"
#include "rgpot/stress.hpp"
#include <ATen/CPUGeneratorImpl.h>

#include <torch/csrc/jit/runtime/graph_executor.h>
#include <torch/torch.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <stdexcept>
#include <string>
#include <vector>

using namespace std::string_literals;

namespace rgpot {

namespace {

// metatensor-torch 0.10.3 Module::to() first moves jit tensors, then walks
// every attribute when `_mts_buffer_names` is missing. Exported PET-MAD
// stores mixed dicts as ordinary attrs; empty containers count as
// non-metatensor and throw. Weights are already moved. Swallow only that
// mixed-dict error. Do not register `_mts_buffer_names` on scripted
// modules: register_attribute corrupts JIT object slots (ivalue getSlot).
bool is_mixed_mts_to_error(const c10::Error &e) {
  const std::string w = e.what_without_backtrace();
  return w.find("metatensor and non-metatensor") != std::string::npos;
}

/// Cell for the neighbour search: each open row of @a box becomes a unit
/// vector normal to the other rows. The search refuses a periodic cell
/// without volume and applies no shift along an open row, so its length does
/// not change a pair.
std::array<double, 9> searchCell(const double *box, const bool periodic[3]) {
  std::array<double, 9> cell;
  std::copy_n(box, cell.size(), cell.begin());
  if (!periodic[0] && !periodic[1] && !periodic[2]) {
    return cell;
  }
  const auto normalTo = [&cell](std::size_t row, std::size_t p, std::size_t q) {
    const double *a = cell.data() + 3 * p;
    const double *b = cell.data() + 3 * q;
    const double n[3] = {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2],
                         a[0] * b[1] - a[1] * b[0]};
    const double length = std::hypot(n[0], n[1], n[2]);
    for (std::size_t k = 0; k < 3; ++k) {
      cell[3 * row + k] = length > 0.0 ? n[k] / length : 0.0;
    }
  };
  for (std::size_t row = 0; row < 3; ++row) {
    if (periodic[row]) {
      continue;
    }
    const std::size_t next = (row + 1) % 3;
    const std::size_t last = (row + 2) % 3;
    if (!periodic[next] || !periodic[last]) {
      // Two open rows. The first takes the Cartesian axis farthest from the
      // periodic row, and the pass over it then makes it normal.
      const std::size_t kept = periodic[next] ? next : last;
      const std::size_t other = periodic[next] ? last : next;
      const double *a = cell.data() + 3 * kept;
      std::size_t far = 0;
      for (std::size_t k = 1; k < 3; ++k) {
        far = std::abs(a[k]) < std::abs(a[far]) ? k : far;
      }
      for (std::size_t k = 0; k < 3; ++k) {
        cell[3 * other + k] = k == far ? 1.0 : 0.0;
      }
      normalTo(row, kept, other);
      normalTo(other, row, kept);
      return cell;
    }
    normalTo(row, next, last);
  }
  return cell;
}

void move_atomistic_model(metatensor_torch::Module &model,
                          torch::Device device) {
  try {
    model.to(device);
  } catch (const c10::Error &e) {
    if (!is_mixed_mts_to_error(e)) {
      throw;
    }
  }
}

void move_atomistic_model(metatensor_torch::Module &model,
                          torch::ScalarType dtype) {
  try {
    model.to(dtype);
  } catch (const c10::Error &e) {
    if (!is_mixed_mts_to_error(e)) {
      throw;
    }
  }
}

// Haar-uniform SO(3) sample from a SEEDED CPU generator. The seed is the
// pass index, so every force call averages over the SAME orientation set:
// the averaged PES is then a fixed, smooth function of the positions.
// Drawing from the global RNG instead makes the effective PES stochastic
// call-to-call (same x, different E/F), which feeds a surrogate
// non-repeatable data and lets optimizer dynamics walk into clash-scale
// geometries.
torch::Tensor random_so3(torch::Device device, torch::ScalarType dtype,
                         uint64_t seed) {
  auto gen = at::detail::createCPUGenerator(seed);
  auto A =
      torch::randn({3, 3}, gen, torch::TensorOptions().dtype(torch::kFloat64));
  auto qr = torch::linalg_qr(A);
  auto Q = std::get<0>(qr);
  auto R = std::get<1>(qr);
  auto d = torch::sign(torch::diagonal(R));
  Q = Q * d.unsqueeze(0);
  if (torch::det(Q).item<double>() < 0) {
    Q.select(1, 0).mul_(-1);
  }
  return Q.to(dtype).to(device);
}

// Rotation-group orbits as signed permutation matrices with det +1.
// Chiral octahedral O = all 24; tetrahedral T = the 12 with an even
// permutation part and an even number of sign flips. Averaging over a GROUP
// makes E_avg exactly G-invariant and F_avg = -grad E_avg an exact identity.
std::vector<torch::Tensor> rotation_group(long n, torch::Device device,
                                          torch::ScalarType dtype) {
  const int perms[6][3] = {{0, 1, 2}, {1, 2, 0}, {2, 0, 1},
                           {0, 2, 1}, {1, 0, 2}, {2, 1, 0}};
  const bool perm_even[6] = {true, true, true, false, false, false};
  std::vector<torch::Tensor> out;
  const bool want_tetra = n < 24;
  for (int p = 0; p < 6; ++p) {
    for (int sbits = 0; sbits < 8; ++sbits) {
      const int s0 = (sbits & 1) ? -1 : 1;
      const int s1 = (sbits & 2) ? -1 : 1;
      const int s2 = (sbits & 4) ? -1 : 1;
      const int n_minus =
          ((sbits & 1) != 0) + ((sbits & 2) != 0) + ((sbits & 4) != 0);
      // det = sign(perm) * s0*s1*s2; keep proper rotations only.
      const int det = (perm_even[p] ? 1 : -1) * s0 * s1 * s2;
      if (det != 1)
        continue;
      if (want_tetra && (!perm_even[p] || (n_minus % 2) != 0))
        continue;
      auto R =
          torch::zeros({3, 3}, torch::TensorOptions().dtype(torch::kFloat64));
      R[0][perms[p][0]] = static_cast<double>(s0);
      R[1][perms[p][1]] = static_cast<double>(s1);
      R[2][perms[p][2]] = static_cast<double>(s2);
      out.push_back(R.to(dtype).to(device));
    }
  }
  return out;
}

metatensor_torch::TensorMap scalar_system_data(const std::string &name,
                                               double value,
                                               torch::Device device,
                                               torch::ScalarType dtype) {
  auto int_opts = torch::TensorOptions().dtype(torch::kInt32).device(device);
  auto values =
      torch::tensor({value}, torch::TensorOptions().dtype(dtype).device(device))
          .reshape({1, 1});
  auto samples = torch::make_intrusive<metatensor_torch::LabelsHolder>(
      "system", torch::zeros({1, 1}, int_opts));
  auto properties = torch::make_intrusive<metatensor_torch::LabelsHolder>(
      name, torch::zeros({1, 1}, int_opts));
  auto block = torch::make_intrusive<metatensor_torch::TensorBlockHolder>(
      values, samples, std::vector<metatensor_torch::Labels>{}, properties);
  auto keys = torch::make_intrusive<metatensor_torch::LabelsHolder>(
      "_", torch::zeros({1, 1}, int_opts));
  return torch::make_intrusive<metatensor_torch::TensorMapHolder>(
      keys, std::vector<metatensor_torch::TensorBlock>{block});
}

} // namespace

void apply_torch_determinism_policy(TorchDeterminismPolicy policy) {
  // Fast: leave process-global LibTorch flags alone so the default path keeps
  // fused CUDA attention and other high-throughput kernels available.
  if (policy != TorchDeterminismPolicy::Strict) {
    return;
  }

  // Strict: request deterministic algorithms (throw when an op has no
  // deterministic implementation) and pin scaled-dot-product attention to the
  // math SDP backend. Flash / memory-efficient / cuDNN SDP are fused CUDA
  // kernels with nondeterministic backward paths; math SDP remains enabled so
  // attention still runs. Also disable TF32 cuBLAS/cuDNN paths: on Ampere+
  // they quantize fp32 to a 10-bit mantissa, so the same model returns
  // different forces on CUDA vs CPU.
  //
  // Additional CUDA/cuDNN process flags that are NOT covered by
  // setDeterministicAlgorithms alone:
  //   - deterministicCuDNN: forces deterministic convolution algorithms
  //   - benchmarkCuDNN=false: auto-tuner picks different kernels run-to-run
  //   - deterministicFillUninitializedMemory: no garbage from uninitialized
  //     tensor storage under autograd
  //
  // CUBLAS_WORKSPACE_CONFIG is process *environment*, not at::globalContext.
  // For CUDA >= 10.2 bit-stable cuBLAS, the host must set
  // CUBLAS_WORKSPACE_CONFIG to ":4096:8" or ":16:8" *before* the first
  // cuBLAS call (see NVIDIA cuBLAS reproducibility docs and
  // at::Context::alertCuBLASConfigNotDeterministic). rgpot cannot inject that
  // into a parent process that already touched cuBLAS.
  //
  // These settings live on at::globalContext() and affect every Torch user
  // in the process.
  auto &ctx = at::globalContext();
  ctx.setDeterministicAlgorithms(true, /*warn_only=*/false);
  ctx.setDeterministicFillUninitializedMemory(true);
  ctx.setDeterministicCuDNN(true);
  ctx.setBenchmarkCuDNN(false);
  ctx.setSDPUseFlash(false);
  ctx.setSDPUseMemEfficient(false);
  ctx.setSDPUseCuDNN(false);
  ctx.setSDPUseMath(true);
  ctx.setAllowTF32CuBLAS(false);
  ctx.setAllowTF32CuDNN(false);
}

namespace {

// Bump when the way a model's output is produced changes without a change to
// the settings below.
constexpr uint64_t kMetatomicKernelVersion = 1;

// Check consistency and the engine path do not change what the model returns,
// so they stay out of the key. Everything else the model sees is in it.
uint64_t metatomic_config_key(const MetatomicConfig &c) {
  Fnv1a fp;
  fp.u64(kMetatomicKernelVersion);
  fp.str(c.model_path);
  fp.str(c.device);
  fp.str(c.length_unit);
  fp.str(c.extensions_directory);
  fp.f64(c.uncertainty_threshold);
  fp.str(c.dtype_override);
  fp.b8(c.random_rotation);
  fp.i64(c.n_symmetry_rotations);
  fp.b8(c.so3_probe_scatter);
  fp.i64(static_cast<int64_t>(c.torch_determinism));
  fp.str(c.task_name);
  fp.i64(c.charge);
  fp.i64(c.spin);
  fp.b8(c.attach_system_extras);
  return fp.h;
}

// The key of a potential is this one xor metatomic_config_key.
uint64_t model_file_key(const std::string &model_path) {
  Fnv1a fp;
  fp.str("model file");
  fileRecord(model_path).addTo(fp);
  return fp.h;
}

} // namespace

void MetatomicPot::setChargeSpin(int charge, int spin) {
  // The part of the loaded model stays. The file may be another one by now.
  const uint64_t model = paramsKey() ^ metatomic_config_key(m_config);
  m_config.charge = charge;
  m_config.spin = spin;
  m_params_key.store(model ^ metatomic_config_key(m_config),
                     std::memory_order_release);
}

MetatomicPot::MetatomicPot(const MetatomicConfig &config)
    : Potential(PotType::Metatomic), m_config(config),
      m_params_key(model_file_key(config.model_path) ^
                   metatomic_config_key(config)), m_model(torch::jit::Module()),
      m_device(torch::Device(c10::DeviceType::CPU)) {

  torch::jit::getProfilingMode() = false;

  // Optional process-global determinism (default Fast = no mutation).
  apply_torch_determinism_policy(m_config.torch_determinism);

  // 1. Load model
  torch::optional<std::string> extensions_directory = torch::nullopt;
  if (!m_config.extensions_directory.empty()) {
    extensions_directory = m_config.extensions_directory;
  }

  m_model = metatomic_torch::load_atomistic_model(m_config.model_path,
                                                  extensions_directory);
  // The key must name the model that was loaded.
  if (paramsKey() != (model_file_key(m_config.model_path) ^
                      metatomic_config_key(m_config))) {
    throw std::runtime_error("MetatomicPot: the model " + m_config.model_path +
                             " was replaced while it was loaded");
  }

  // 2. Extract capabilities and neighbor list requests
  m_capabilities =
      m_model.run_method("capabilities")
          .toCustomClass<metatomic_torch::ModelCapabilitiesHolder>();
  auto requests_ivalue = m_model.run_method("requested_neighbor_lists");
  for (const auto &request_ivalue : requests_ivalue.toList()) {
    auto request =
        request_ivalue.get()
            .toCustomClass<metatomic_torch::NeighborListOptionsHolder>();
    m_nl_requests.push_back(request);
  }

  // The charge and multiplicity reach the model as the rgpot:: system data it
  // declares. With check_consistency metatomic rejects a System that lacks a
  // declared input or carries an undeclared one.
  if (m_model.find_method("requested_inputs")) {
    const auto inputs = m_model.run_method("requested_inputs").toGenericDict();
    m_attach_charge = inputs.contains(std::string("rgpot::charge"));
    m_attach_spin_multiplicity =
        inputs.contains(std::string("rgpot::spin_multiplicity"));
    m_attach_spin = inputs.contains(std::string("rgpot::spin"));
  }
  if (m_config.attach_system_extras) {
    m_attach_charge = m_attach_spin_multiplicity = m_attach_spin = true;
  }

  // 3. Device selection
  torch::optional<std::string> desired = torch::nullopt;
  if (!m_config.device.empty()) {
    desired = m_config.device;
  }
  auto device_type =
      metatomic_torch::pick_device(m_capabilities->supported_devices, desired);
  m_device = torch::Device(device_type);

  // 4. Data type
  if (m_capabilities->dtype() == "float64") {
    m_dtype = torch::kFloat64;
  } else if (m_capabilities->dtype() == "float32") {
    m_dtype = torch::kFloat32;
  } else {
    throw std::runtime_error("Unsupported dtype: " + m_capabilities->dtype());
  }
  if (!m_config.dtype_override.empty()) {
    if (m_config.dtype_override == "float64") {
      m_dtype = torch::kFloat64;
    } else if (m_config.dtype_override == "float32") {
      m_dtype = torch::kFloat32;
    }
  }

  move_atomistic_model(m_model, m_device);
  if (!m_config.dtype_override.empty() &&
      m_dtype != (m_capabilities->dtype() == "float64" ? torch::kFloat64
                                                       : torch::kFloat32)) {
    try {
      move_atomistic_model(m_model, m_dtype);
    } catch (const std::exception &) {
      if (m_capabilities->dtype() == "float64") {
        m_dtype = torch::kFloat64;
      } else {
        m_dtype = torch::kFloat32;
      }
    }
  }

  // 5. Resolve energy output key
  auto outputs = m_capabilities->outputs();
  m_energy_key =
      metatomic_torch::pick_output("energy", outputs, torch::nullopt);
  if (!outputs.contains(m_energy_key)) {
    throw std::runtime_error("Missing energy output in metatomic model");
  }

  // 6. Evaluation options
  m_eval_options =
      torch::make_intrusive<metatomic_torch::ModelEvaluationOptionsHolder>();
  m_eval_options->set_length_unit(m_config.length_unit);

  auto model_output = outputs.at(m_energy_key);
  auto requested_output =
      torch::make_intrusive<metatomic_torch::ModelOutputHolder>();
  requested_output->per_atom = model_output->per_atom;
  requested_output->explicit_gradients = {};
  requested_output->set_quantity("energy");
  requested_output->set_unit("eV");
  m_eval_options->outputs.insert(m_energy_key, requested_output);

  // Optional per-atom energy_uncertainty (eOn metatomic UQ path)
  m_uncertainty_threshold = m_config.uncertainty_threshold;
  if (m_uncertainty_threshold > 0) {
    try {
      m_energy_uncertainty_key = metatomic_torch::pick_output(
          "energy_uncertainty", outputs, torch::nullopt);
      if (outputs.contains(m_energy_uncertainty_key)) {
        auto uq_info = outputs.at(m_energy_uncertainty_key);
        if (uq_info->per_atom) {
          auto requested_uq =
              torch::make_intrusive<metatomic_torch::ModelOutputHolder>();
          requested_uq->per_atom = true;
          requested_uq->explicit_gradients = {};
          requested_uq->set_quantity("energy");
          requested_uq->set_unit("eV");
          m_eval_options->outputs.insert(m_energy_uncertainty_key,
                                         requested_uq);
        } else {
          m_uncertainty_threshold = -1.0;
        }
      } else {
        m_uncertainty_threshold = -1.0;
      }
    } catch (...) {
      m_uncertainty_threshold = -1.0;
    }
  }

  m_check_consistency = m_config.check_consistency;
}

void MetatomicPot::attachSystemExtras(
    const metatomic_torch::System &system) const {
  // add_data rejects bare names that are not known outputs; extras must be
  // <domain>::<name>. The multiplicity goes under the metatomic name and the
  // UMA/fairchem "spin" alias.
  const auto charge = static_cast<double>(m_config.charge);
  const auto spin = static_cast<double>(m_config.spin);
  if (m_attach_charge) {
    system->add_data("rgpot::charge",
                     scalar_system_data("charge", charge, m_device, m_dtype));
  }
  if (m_attach_spin_multiplicity) {
    system->add_data(
        "rgpot::spin_multiplicity",
        scalar_system_data("spin_multiplicity", spin, m_device, m_dtype));
  }
  if (m_attach_spin) {
    system->add_data("rgpot::spin",
                     scalar_system_data("spin", spin, m_device, m_dtype));
  }
}

void MetatomicPot::forceImpl(const ForceInput &in, ForceOut *out) const {
  std::lock_guard<std::mutex> lock(m_mutex);

  long nAtoms = static_cast<long>(in.nAtoms);
  const bool use_rotation =
      m_config.random_rotation || m_config.n_symmetry_rotations > 0;
  const bool probe_scatter =
      m_config.so3_probe_scatter && m_config.n_symmetry_rotations > 0;
  // Group orbit when the request reaches a group size; identity-first probe
  // mode adds the unrotated pass in front of the probes.
  std::vector<torch::Tensor> group_rots;
  if (m_config.n_symmetry_rotations >= 12) {
    group_rots =
        rotation_group(m_config.n_symmetry_rotations, m_device, m_dtype);
  }
  const long n_rot_passes =
      !group_rots.empty()
          ? static_cast<long>(group_rots.size())
          : (m_config.n_symmetry_rotations > 0 ? m_config.n_symmetry_rotations
                                               : 1);
  const long n_passes = probe_scatter ? n_rot_passes + 1 : n_rot_passes;

  auto f64_options =
      torch::TensorOptions().dtype(torch::kFloat64).device(torch::kCPU);

  if (m_cached_natoms != in.nAtoms) {
    std::vector<int32_t> types_vec(in.atmnrs, in.atmnrs + nAtoms);
    m_cached_types =
        torch::tensor(types_vec, torch::TensorOptions().dtype(torch::kInt32))
            .to(m_device);
    m_cached_natoms = in.nAtoms;
  }
  auto atomic_types = m_cached_types;

  double energy_acc = 0.0;
  auto forces_acc = torch::zeros({nAtoms, 3}, f64_options);
  // Force samples (CPU float64, n_passes x nAtoms x 3) for orientation force
  // uncertainty in eV/A — energy scatter is not a force-tolerance scale.
  std::vector<torch::Tensor> force_samples;
  if (n_passes > 1) {
    force_samples.reserve(static_cast<size_t>(n_passes));
  }
  double model_uq_mean = 0.0;
  bool have_model_uq = false;

  for (long i_pass = 0; i_pass < n_passes; ++i_pass) {
    torch::Tensor R =
        torch::eye(3, torch::TensorOptions().dtype(m_dtype).device(m_device));
    const bool identity_pass = probe_scatter && i_pass == 0;
    if (use_rotation && !identity_pass) {
      const long i_rot = probe_scatter ? i_pass - 1 : i_pass;
      if (!group_rots.empty()) {
        R = group_rots[static_cast<size_t>(i_rot)];
      } else {
        // Fixed per-pass seed: pass i uses the same orientation on every
        // call, so the averaged PES is deterministic (Monte Carlo regime,
        // n_symmetry_rotations < 12).
        R = random_so3(m_device, m_dtype,
                       0x50333A5EEDULL + static_cast<uint64_t>(i_rot));
      }
    }
    auto R_cpu = R.to(torch::kCPU).to(torch::kFloat64);

    auto pos_cpu =
        torch::from_blob(const_cast<double *>(in.pos), {nAtoms, 3}, f64_options)
            .clone();
    auto cell_cpu =
        torch::from_blob(const_cast<double *>(in.box), {3, 3}, f64_options)
            .clone();
    if (use_rotation && !identity_pass) {
      // Rotate about the centroid: rotation about the origin also drags the
      // molecule through the model's input space, mixing orientation error
      // with translation error.
      auto centroid = pos_cpu.mean(0, /*keepdim=*/true);
      pos_cpu = (pos_cpu - centroid).matmul(R_cpu.transpose(0, 1)) + centroid;
      cell_cpu = cell_cpu.matmul(R_cpu.transpose(0, 1));
    }

    std::vector<double> pos_buf(static_cast<size_t>(nAtoms) * 3);
    std::vector<double> cell_buf(9);
    std::memcpy(pos_buf.data(), pos_cpu.contiguous().data_ptr<double>(),
                pos_buf.size() * sizeof(double));
    std::memcpy(cell_buf.data(), cell_cpu.contiguous().data_ptr<double>(),
                9 * sizeof(double));

    auto torch_positions =
        torch::from_blob(pos_buf.data(), {nAtoms, 3}, f64_options)
            .to(m_dtype)
            .to(m_device)
            .set_requires_grad(true);

    auto torch_cell = torch::from_blob(cell_buf.data(), {3, 3}, f64_options)
                          .to(m_dtype)
                          .to(m_device);

    auto cell_norms = torch::norm(torch_cell, 2, /*dim=*/1);
    auto torch_pbc = cell_norms.abs() > 1e-9;
    bool periodic[3] = {torch_pbc[0].item<bool>(), torch_pbc[1].item<bool>(),
                        torch_pbc[2].item<bool>()};

    auto system = torch::make_intrusive<metatomic_torch::SystemHolder>(
        atomic_types, torch_positions, torch_cell, torch_pbc);
    attachSystemExtras(system);

    for (const auto &request : m_nl_requests) {
      auto neighbors = computeNeighbors(request, nAtoms, pos_buf.data(),
                                        cell_buf.data(), periodic);
      metatomic_torch::register_autograd_neighbors(system, neighbors,
                                                   m_check_consistency);
      system->add_neighbor_list(request, neighbors);
    }

    auto ivalue_output = m_model.forward({
        std::vector<metatomic_torch::System>{system},
        m_eval_options,
        m_check_consistency,
    });
    auto dict_output = ivalue_output.toGenericDict();
    auto output_map = dict_output.at(m_energy_key)
                          .toCustomClass<metatensor_torch::TensorMapHolder>();

    if (m_uncertainty_threshold > 0 && i_pass == 0 &&
        !m_energy_uncertainty_key.empty() &&
        dict_output.contains(m_energy_uncertainty_key)) {
      try {
        auto uncertainty_map =
            dict_output.at(m_energy_uncertainty_key)
                .toCustomClass<metatensor_torch::TensorMapHolder>();
        auto uncertainty_block =
            metatensor_torch::TensorMapHolder::block_by_id(uncertainty_map, 0);
        auto flat_uncertainty =
            uncertainty_block->values().reshape({-1}).to(torch::kCPU);
        if (flat_uncertainty.numel() > 0) {
          model_uq_mean =
              flat_uncertainty.to(torch::kFloat64).mean().item<double>();
          have_model_uq = true;
        }
      } catch (...) {
      }
    }

    auto energy_block =
        metatensor_torch::TensorMapHolder::block_by_id(output_map, 0);
    auto energy_tensor = energy_block->values();
    const double e_pass = energy_tensor.sum().item<double>();
    if (!probe_scatter) {
      energy_acc += e_pass;
    }

    energy_tensor.backward(torch::ones_like(energy_tensor));
    auto positions_grad = system->positions().grad();
    auto forces_tensor = (-positions_grad).to(torch::kCPU).to(torch::kFloat64);
    if (use_rotation) {
      forces_tensor = forces_tensor.matmul(R_cpu);
    }
    if (probe_scatter && identity_pass) {
      // Probe mode: the unrotated pass alone steers geometry (energy and
      // forces from this pass only).
      energy_acc = e_pass;
      forces_acc = forces_tensor.clone();
    } else if (probe_scatter) {
      force_samples.push_back(forces_tensor.clone());
    } else {
      forces_acc += forces_tensor;
      if (n_passes > 1) {
        force_samples.push_back(forces_tensor.clone());
      }
    }
  }

  const double inv_n =
      probe_scatter ? 1.0 : 1.0 / static_cast<double>(n_passes);
  out->energy = energy_acc * inv_n;
  forces_acc = forces_acc * inv_n;
  std::memcpy(out->F, forces_acc.contiguous().data_ptr<double>(),
              in.nAtoms * 3 * sizeof(double));

  if (have_model_uq) {
    // energy_uncertainty is an RMS-like energy scale (eV). The variance slot
    // stores its square, so one square root recovers the reported scale.
    out->variance = modelUncertaintyVariance(model_uq_mean);
  } else if (n_passes > 1 && !force_samples.empty()) {
    // Mean-square force residual over orientations (eV^2/A^2). The square
    // root is the force-scale uncertainty used for criterion smearing.
    // Energy orientation scatter can be several eV on non-invariant
    // evaluations and must not raise the force tolerance.
    double acc2 = 0.0;
    const double n_comp = static_cast<double>(nAtoms) * 3.0 *
                          static_cast<double>(force_samples.size());
    // Deviation reference: the output force -- the orientation-average in
    // averaging mode, the unrotated force in probe mode. Either way the
    // residual measures how much orientation moves the force actually used.
    for (const auto &F_i : force_samples) {
      auto d = F_i - forces_acc;
      acc2 += d.square().sum().item<double>();
    }
    out->variance = forceScatterVariance(acc2, n_comp);
  } else {
    out->variance = 0.0;
  }
  clearStress(out);
}

void MetatomicPot::forceBatchImpl(const ForceBatch &batch) const {
  const bool plain =
      !m_config.random_rotation && m_config.n_symmetry_rotations <= 0;
  auto sequential = [&]() {
    for (size_t i = 0; i < batch.nSystems; ++i) {
      forceImpl(batch.in[i], &batch.out[i]);
    }
  };
  if (!plain || batch.nSystems < 2) {
    sequential();
    return;
  }

  try {
    std::lock_guard<std::mutex> lock(m_mutex);
    auto f64_options =
        torch::TensorOptions().dtype(torch::kFloat64).device(torch::kCPU);
    std::vector<metatomic_torch::System> systems;
    std::vector<torch::Tensor> pos_tensors;
    systems.reserve(batch.nSystems);
    pos_tensors.reserve(batch.nSystems);

    for (size_t s = 0; s < batch.nSystems; ++s) {
      const ForceInput &in = batch.in[s];
      const long nAtoms = static_cast<long>(in.nAtoms);
      if (in.atmnrs == nullptr) {
        throw std::runtime_error(
            "metatomic batch: atomic numbers are required");
      }
      auto torch_positions = torch::from_blob(const_cast<double *>(in.pos),
                                              {nAtoms, 3}, f64_options)
                                 .to(m_dtype)
                                 .to(m_device)
                                 .set_requires_grad(true);
      pos_tensors.push_back(torch_positions);
      auto torch_cell =
          torch::from_blob(const_cast<double *>(in.box), {3, 3}, f64_options)
              .to(m_dtype)
              .to(m_device);
      auto cell_norms = torch::norm(torch_cell, 2, /*dim=*/1);
      auto torch_pbc = cell_norms.abs() > 1e-9;
      bool periodic[3] = {torch_pbc[0].item<bool>(), torch_pbc[1].item<bool>(),
                          torch_pbc[2].item<bool>()};
      std::vector<int32_t> types_vec(in.atmnrs, in.atmnrs + nAtoms);
      auto atomic_types =
          torch::tensor(types_vec, torch::TensorOptions().dtype(torch::kInt32))
              .to(m_device);
      auto system = torch::make_intrusive<metatomic_torch::SystemHolder>(
          atomic_types, torch_positions, torch_cell, torch_pbc);
      attachSystemExtras(system);
      for (const auto &request : m_nl_requests) {
        auto neighbors =
            computeNeighbors(request, nAtoms, in.pos, in.box, periodic);
        metatomic_torch::register_autograd_neighbors(system, neighbors,
                                                     m_check_consistency);
        system->add_neighbor_list(request, neighbors);
      }
      systems.push_back(system);
    }

    auto ivalue_output = m_model.forward({
        systems,
        m_eval_options,
        m_check_consistency,
    });
    auto dict_output = ivalue_output.toGenericDict();
    auto output_map = dict_output.at(m_energy_key)
                          .toCustomClass<metatensor_torch::TensorMapHolder>();
    auto energy_block =
        metatensor_torch::TensorMapHolder::block_by_id(output_map, 0);
    auto energy_values = energy_block->values();
    auto samples = energy_block->samples();
    const bool per_atom = samples->size() > 0 && samples->names().size() > 1;
    if (per_atom) {
      auto system_col = samples->column("system").to(torch::kCPU);
      auto flat_energies = energy_values.reshape({-1}).to(torch::kCPU);
      for (size_t s = 0; s < batch.nSystems; ++s) {
        auto mask = (system_col == static_cast<int64_t>(s));
        batch.out[s].energy = flat_energies.index({mask})
                                  .sum()
                                  .to(torch::kFloat64)
                                  .item<double>();
      }
      energy_values.sum().backward();
    } else {
      auto cpu_energies = energy_values.to(torch::kCPU).to(torch::kFloat64);
      for (size_t s = 0; s < batch.nSystems; ++s) {
        batch.out[s].energy =
            cpu_energies[static_cast<int64_t>(s)].sum().item<double>();
      }
      energy_values.backward(torch::ones_like(energy_values));
    }
    for (size_t s = 0; s < batch.nSystems; ++s) {
      auto positions_grad = pos_tensors[s].grad();
      if (!positions_grad.defined()) {
        throw std::runtime_error("metatomic batch: a system produced no force");
      }
      auto forces_tensor =
          (-positions_grad).to(torch::kCPU).to(torch::kFloat64);
      const size_t n = batch.in[s].nAtoms * 3;
      std::memcpy(batch.out[s].F, forces_tensor.contiguous().data_ptr<double>(),
                  n * sizeof(double));
      batch.out[s].variance = 0.0;
      clearStress(&batch.out[s]);
    }
  } catch (const std::exception &) {
    sequential();
  }
}

metatensor_torch::TensorBlock MetatomicPot::computeNeighbors(
    metatomic_torch::NeighborListOptions request, long nAtoms,
    const double *positions, const double *box, const bool periodic[3]) const {

  auto cutoff = request->engine_cutoff(m_config.length_unit);
  nlist::Query query;
  query.cutoff = cutoff;
  query.shape = request->full_list()
                    ? nlist::Shape{nlist::Pairs{nlist::Shell::Full}}
                    : nlist::Shape{nlist::Pairs{nlist::Shell::Half}};
  query.cut = nlist::Cut::Strict;
  if constexpr (requires { request->strict(); }) {
    query.cut = request->strict() ? nlist::Cut::Strict : nlist::Cut::Loose;
  }
  query.periodic = {periodic[0], periodic[1], periodic[2]};
  query.fields.shifts = true;
  query.fields.vectors = true;
  query.fields.distances = false;
  double closed[9];
  for (int k = 0; k < 9; ++k) {
    closed[k] = periodic[k / 3] ? box[k] : 0.0;
  }
  nlist::requireSeparateAtoms(positions, static_cast<std::size_t>(nAtoms), closed,
                              "MetatomicPot: the force is undefined for coincident atoms");
  auto held = std::make_shared<nlist::Table>();
  const std::array<double, 9> cell = searchCell(box, periodic);
  nlist::build(*held, positions, static_cast<std::size_t>(nAtoms), cell.data(),
               query);

  auto n_pairs = static_cast<int64_t>(held->size());
  auto labels_options_cpu =
      torch::TensorOptions().dtype(torch::kInt32).device(torch::kCPU);
  auto pair_samples_values = torch::empty({n_pairs, 5}, labels_options_cpu);
  if (n_pairs > 0) {
    auto pair_samples_values_ptr = pair_samples_values.accessor<int32_t, 2>();
    for (int64_t i = 0; i < n_pairs; i++) {
      const auto p = static_cast<std::size_t>(i);
      pair_samples_values_ptr[i][0] = held->first[p];
      pair_samples_values_ptr[i][1] = held->second[p];
      pair_samples_values_ptr[i][2] = held->shift[3 * p];
      pair_samples_values_ptr[i][3] = held->shift[3 * p + 1];
      pair_samples_values_ptr[i][4] = held->shift[3 * p + 2];
    }
  }

  // The distance vectors stay in the table. The extra axis is a view.
  auto pair_vectors =
      n_pairs == 0 ? torch::empty({0, 3, 1},
                                  torch::TensorOptions().dtype(torch::kFloat64))
                   : torch::from_blob(
                         held->vector.data(), {n_pairs, 3}, [held](void *) {},
                         torch::TensorOptions().dtype(torch::kFloat64))
                         .unsqueeze(-1);

  auto neighbor_samples = torch::make_intrusive<metatensor_torch::LabelsHolder>(
      std::vector<std::string>{"first_atom", "second_atom", "cell_shift_a",
                               "cell_shift_b", "cell_shift_c"},
      pair_samples_values.to(m_device));

  auto labels_options_dev =
      torch::TensorOptions().dtype(torch::kInt32).device(m_device);
  auto neighbor_component =
      torch::make_intrusive<metatensor_torch::LabelsHolder>(
          "xyz", torch::tensor({0, 1, 2}, labels_options_dev).reshape({3, 1}));
  auto neighbor_properties =
      torch::make_intrusive<metatensor_torch::LabelsHolder>(
          "distance", torch::zeros({1, 1}, labels_options_dev));

  return torch::make_intrusive<metatensor_torch::TensorBlockHolder>(
      pair_vectors.to(m_dtype).to(m_device), neighbor_samples,
      std::vector<metatensor_torch::Labels>{neighbor_component},
      neighbor_properties);
}

metatensor_torch::TensorBlock MetatomicPot::computeNeighborsAutograd(
    metatomic_torch::NeighborListOptions request, long nAtoms,
    const double *positions, const double *box, const bool periodic[3],
    const torch::Tensor &torch_positions,
    const torch::Tensor &torch_cell) const {
  auto cutoff = request->engine_cutoff(m_config.length_unit);
  nlist::Query query;
  query.cutoff = cutoff;
  query.shape = request->full_list()
                    ? nlist::Shape{nlist::Pairs{nlist::Shell::Full}}
                    : nlist::Shape{nlist::Pairs{nlist::Shell::Half}};
  query.cut = nlist::Cut::Strict;
  if constexpr (requires { request->strict(); }) {
    query.cut = request->strict() ? nlist::Cut::Strict : nlist::Cut::Loose;
  }
  query.periodic = {periodic[0], periodic[1], periodic[2]};
  query.fields.shifts = true;
  query.fields.vectors = false;
  query.fields.distances = false;
  double closed[9];
  for (int k = 0; k < 9; ++k) {
    closed[k] = periodic[k / 3] ? box[k] : 0.0;
  }
  nlist::requireSeparateAtoms(
      positions, static_cast<std::size_t>(nAtoms), closed,
      "MetatomicPot: the Hessian-vector product is undefined for coincident "
      "atoms");
  nlist::Table table;
  const std::array<double, 9> cell = searchCell(box, periodic);
  nlist::build(table, positions, static_cast<std::size_t>(nAtoms), cell.data(),
               query);

  const auto n_pairs = static_cast<int64_t>(table.size());
  auto labels_options_cpu =
      torch::TensorOptions().dtype(torch::kInt32).device(torch::kCPU);
  auto index_options_cpu =
      torch::TensorOptions().dtype(torch::kLong).device(torch::kCPU);
  auto shift_options_cpu =
      torch::TensorOptions().dtype(torch::kFloat64).device(torch::kCPU);

  auto pair_samples_values = torch::empty({n_pairs, 5}, labels_options_cpu);
  auto first_idx_cpu = torch::empty({n_pairs}, index_options_cpu);
  auto second_idx_cpu = torch::empty({n_pairs}, index_options_cpu);
  auto shifts_cpu = torch::empty({n_pairs, 3}, shift_options_cpu);
  if (n_pairs > 0) {
    auto samples_acc = pair_samples_values.accessor<int32_t, 2>();
    auto first_acc = first_idx_cpu.accessor<int64_t, 1>();
    auto second_acc = second_idx_cpu.accessor<int64_t, 1>();
    auto shifts_acc = shifts_cpu.accessor<double, 2>();
    for (int64_t i = 0; i < n_pairs; ++i) {
      const auto p = static_cast<std::size_t>(i);
      const int32_t a = table.first[p];
      const int32_t b = table.second[p];
      const int32_t s0 = table.shift[3 * p];
      const int32_t s1 = table.shift[3 * p + 1];
      const int32_t s2 = table.shift[3 * p + 2];
      samples_acc[i][0] = a;
      samples_acc[i][1] = b;
      samples_acc[i][2] = s0;
      samples_acc[i][3] = s1;
      samples_acc[i][4] = s2;
      first_acc[i] = static_cast<int64_t>(a);
      second_acc[i] = static_cast<int64_t>(b);
      shifts_acc[i][0] = static_cast<double>(s0);
      shifts_acc[i][1] = static_cast<double>(s1);
      shifts_acc[i][2] = static_cast<double>(s2);
    }
  }

  auto first_idx = first_idx_cpu.to(m_device);
  auto second_idx = second_idx_cpu.to(m_device);
  auto shifts_t = shifts_cpu.to(m_dtype).to(m_device);
  // Differentiable ATen pair vectors: keeps second-order autograd intact
  // without relying on custom register_autograd_neighbors double backward.
  auto pair_vectors = (torch_positions.index_select(0, second_idx) -
                       torch_positions.index_select(0, first_idx) +
                       shifts_t.matmul(torch_cell))
                          .unsqueeze(-1);

  auto neighbor_samples = torch::make_intrusive<metatensor_torch::LabelsHolder>(
      std::vector<std::string>{"first_atom", "second_atom", "cell_shift_a",
                               "cell_shift_b", "cell_shift_c"},
      pair_samples_values.to(m_device));

  auto labels_options_dev =
      torch::TensorOptions().dtype(torch::kInt32).device(m_device);
  auto neighbor_component =
      torch::make_intrusive<metatensor_torch::LabelsHolder>(
          "xyz", torch::tensor({0, 1, 2}, labels_options_dev).reshape({3, 1}));
  auto neighbor_properties =
      torch::make_intrusive<metatensor_torch::LabelsHolder>(
          "distance", torch::zeros({1, 1}, labels_options_dev));

  return torch::make_intrusive<metatensor_torch::TensorBlockHolder>(
      pair_vectors, neighbor_samples,
      std::vector<metatensor_torch::Labels>{neighbor_component},
      neighbor_properties);
}

void MetatomicPot::hessianVectorImpl(const ForceInput &in, const double *v,
                                     double *hv_out) const {
  if (in.nAtoms == 0 || in.pos == nullptr || in.atmnrs == nullptr ||
      in.box == nullptr || v == nullptr || hv_out == nullptr) {
    throw std::invalid_argument(
        "MetatomicPot::hessianVectorImpl: non-null inputs and nAtoms > 0 are "
        "required");
  }

  std::lock_guard<std::mutex> lock(m_mutex);

  const long nAtoms = static_cast<long>(in.nAtoms);
  const bool use_rotation =
      m_config.random_rotation || m_config.n_symmetry_rotations > 0;
  const bool probe_scatter =
      m_config.so3_probe_scatter && m_config.n_symmetry_rotations > 0;

  std::vector<torch::Tensor> group_rots;
  if (!probe_scatter && m_config.n_symmetry_rotations >= 12) {
    group_rots =
        rotation_group(m_config.n_symmetry_rotations, m_device, m_dtype);
  }
  // In probe_scatter mode only pass 0 (identity) defines the energy and forces.
  const long n_passes =
      probe_scatter
          ? 1
          : (!group_rots.empty()
                 ? static_cast<long>(group_rots.size())
                 : (m_config.n_symmetry_rotations > 0
                        ? m_config.n_symmetry_rotations
                        : 1));

  auto f64_options =
      torch::TensorOptions().dtype(torch::kFloat64).device(torch::kCPU);

  std::vector<int32_t> types_vec(in.atmnrs, in.atmnrs + nAtoms);
  auto atomic_types =
      torch::tensor(types_vec, torch::TensorOptions().dtype(torch::kInt32))
          .to(m_device);

  // Clone tangent upfront so in-place v == hv_out is safe.
  auto v_cpu =
      torch::from_blob(const_cast<double *>(v), {nAtoms, 3}, f64_options)
          .clone();
  auto hv_acc = torch::zeros({nAtoms, 3}, f64_options);

  for (long i_pass = 0; i_pass < n_passes; ++i_pass) {
    torch::Tensor R =
        torch::eye(3, torch::TensorOptions().dtype(m_dtype).device(m_device));
    const bool rotate_pass = use_rotation && !probe_scatter;
    if (rotate_pass) {
      if (!group_rots.empty()) {
        R = group_rots[static_cast<size_t>(i_pass)];
      } else {
        R = random_so3(m_device, m_dtype,
                       0x50333A5EEDULL + static_cast<uint64_t>(i_pass));
      }
    }
    auto R_cpu = R.to(torch::kCPU).to(torch::kFloat64);

    auto pos_cpu =
        torch::from_blob(const_cast<double *>(in.pos), {nAtoms, 3}, f64_options)
            .clone();
    auto cell_cpu =
        torch::from_blob(const_cast<double *>(in.box), {3, 3}, f64_options)
            .clone();
    auto v_rot_cpu = v_cpu;
    if (rotate_pass) {
      // Exact linear map A(x) = (x - mean(x)) R^T + mean(x) and its tangent
      // A(v) = (v - mean(v)) R^T + mean(v).
      auto centroid = pos_cpu.mean(0, /*keepdim=*/true);
      pos_cpu = (pos_cpu - centroid).matmul(R_cpu.transpose(0, 1)) + centroid;
      cell_cpu = cell_cpu.matmul(R_cpu.transpose(0, 1));
      auto v_mean = v_cpu.mean(0, /*keepdim=*/true);
      v_rot_cpu = (v_cpu - v_mean).matmul(R_cpu.transpose(0, 1)) + v_mean;
    }

    std::vector<double> pos_buf(static_cast<size_t>(nAtoms) * 3);
    std::vector<double> cell_buf(9);
    std::memcpy(pos_buf.data(), pos_cpu.contiguous().data_ptr<double>(),
                pos_buf.size() * sizeof(double));
    std::memcpy(cell_buf.data(), cell_cpu.contiguous().data_ptr<double>(),
                9 * sizeof(double));

    auto torch_positions =
        torch::from_blob(pos_buf.data(), {nAtoms, 3}, f64_options)
            .to(m_dtype)
            .to(m_device)
            .set_requires_grad(true);
    auto torch_cell = torch::from_blob(cell_buf.data(), {3, 3}, f64_options)
                          .to(m_dtype)
                          .to(m_device);
    auto v_rot_dev = v_rot_cpu.to(m_dtype).to(m_device);

    auto cell_norms = torch::norm(torch_cell, 2, /*dim=*/1);
    auto torch_pbc = cell_norms.abs() > 1e-9;
    bool periodic[3] = {torch_pbc[0].item<bool>(), torch_pbc[1].item<bool>(),
                        torch_pbc[2].item<bool>()};

    auto system = torch::make_intrusive<metatomic_torch::SystemHolder>(
        atomic_types, torch_positions, torch_cell, torch_pbc);
    attachSystemExtras(system);

    for (const auto &request : m_nl_requests) {
      auto neighbors = computeNeighborsAutograd(
          request, nAtoms, pos_buf.data(), cell_buf.data(), periodic,
          torch_positions, torch_cell);
      system->add_neighbor_list(request, neighbors);
    }

    auto ivalue_output = m_model.forward({
        std::vector<metatomic_torch::System>{system},
        m_eval_options,
        m_check_consistency,
    });
    auto dict_output = ivalue_output.toGenericDict();
    auto output_map = dict_output.at(m_energy_key)
                          .toCustomClass<metatensor_torch::TensorMapHolder>();
    auto energy_block =
        metatensor_torch::TensorMapHolder::block_by_id(output_map, 0);
    auto energy_scalar = energy_block->values().sum();

    if (energy_scalar.requires_grad()) {
      auto grads = torch::autograd::grad({energy_scalar}, {torch_positions},
                                         /*grad_outputs=*/{},
                                         /*retain_graph=*/true,
                                         /*create_graph=*/true,
                                         /*allow_unused=*/true);
      if (!grads.empty() && grads[0].defined() && grads[0].requires_grad()) {
        auto gv = (grads[0] * v_rot_dev).sum();
        if (gv.requires_grad()) {
          auto hvp_grads = torch::autograd::grad({gv}, {torch_positions},
                                                 /*grad_outputs=*/{},
                                                 /*retain_graph=*/false,
                                                 /*create_graph=*/false,
                                                 /*allow_unused=*/true);
          if (!hvp_grads.empty() && hvp_grads[0].defined()) {
            auto hv_pass =
                hvp_grads[0].detach().to(torch::kCPU).to(torch::kFloat64);
            if (rotate_pass) {
              // Adjoint A^T(y) = (y - mean(y)) R + mean(y) preserves symmetry
              // H_pass = A^T H_model A.
              auto hv_mean = hv_pass.mean(0, /*keepdim=*/true);
              hv_pass = (hv_pass - hv_mean).matmul(R_cpu) + hv_mean;
            }
            hv_acc += hv_pass;
          }
        }
      }
    }
  }

  const double inv_n = 1.0 / static_cast<double>(n_passes);
  hv_acc = hv_acc * inv_n;
  std::memcpy(hv_out, hv_acc.contiguous().data_ptr<double>(),
              in.nAtoms * 3 * sizeof(double));
}

} // namespace rgpot
