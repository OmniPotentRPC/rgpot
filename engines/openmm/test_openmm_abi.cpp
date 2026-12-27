// MIT License
// Copyright 2023--present rgpot developers

// The generic MD session ABI around the OpenMM engine: the periodic box in
// Angstrom, the constraint force of run_langevin in eV/Angstrom, optional
// callbacks of a short vtable, the errors of invalid requests, a state that is
// not finite, the forces and the slanted cells that a session refuses, and
// potentials and sessions made on several threads.

#include "rgpot/ExternalPot/external_potentials.h"
#include "rgpot/ExternalPot/md_units.hpp"

#include <openmm/AndersenThermostat.h>
#include <openmm/CMMotionRemover.h>
#include <openmm/CustomExternalForce.h>
#include <openmm/CustomNonbondedForce.h>
#include <openmm/MonteCarloAnisotropicBarostat.h>
#include <openmm/MonteCarloBarostat.h>
#include <openmm/MonteCarloFlexibleBarostat.h>
#include <openmm/MonteCarloMembraneBarostat.h>
#include <openmm/NonbondedForce.h>
#include <openmm/Platform.h>
#include <openmm/System.h>
#include <openmm/serialization/XmlSerializer.h>

#include <atomic>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <thread>
#include <utility>
#include <vector>

namespace {

void require(bool condition, const std::string &message) {
  if (!condition) {
    throw std::runtime_error(message);
  }
}

bool near(double a, double b, double tolerance) {
  return std::abs(a - b) <= tolerance * std::max(1.0, std::abs(b));
}

std::string xml_of(OpenMM::System &system) {
  std::ostringstream xml;
  OpenMM::XmlSerializer::serialize<OpenMM::System>(&system, "System", xml);
  return xml.str();
}

struct Owned {
  rgpot_md_session *session;
  ~Owned() { rgpot_md_session_destroy(session); }
};

Owned open(const char *library, const std::string &xml) {
  char error[512] = {};
  rgpot_md_session *session = rgpot_md_session_create(
      "openmm", library, xml.data(), xml.size(), "Reference", error,
      sizeof(error));
  require(session != nullptr, std::string("create: ") + error);
  return {session};
}

// A pair of particles that interact only through the periodic image.
void check_box_in_angstrom(const char *library) {
  OpenMM::System system;
  system.addParticle(10.0);
  system.addParticle(10.0);
  system.setDefaultPeriodicBoxVectors(OpenMM::Vec3(30.0, 0, 0),
                                      OpenMM::Vec3(0, 30.0, 0),
                                      OpenMM::Vec3(0, 0, 30.0));
  auto *pair = new OpenMM::CustomNonbondedForce("100*(1-r/rc)^2");
  pair->addGlobalParameter("rc", 0.8);
  pair->addParticle({});
  pair->addParticle({});
  pair->setNonbondedMethod(OpenMM::CustomNonbondedForce::CutoffPeriodic);
  pair->setCutoffDistance(0.8);
  system.addForce(pair);
  Owned owned = open(library, xml_of(system));

  char error[512] = {};
  const double box[9] = {30.0, 0, 0, 0, 30.0, 0, 0, 0, 30.0};
  require(rgpot_md_session_set_periodic_box(owned.session, box, error,
                                            sizeof(error)) == 0,
          std::string("set_periodic_box: ") + error);
  double back[9] = {};
  require(rgpot_md_session_get_periodic_box(owned.session, back, error,
                                            sizeof(error)) == 0,
          std::string("get_periodic_box: ") + error);
  for (int k = 0; k < 9; ++k) {
    require(near(back[k], box[k], 1.0e-12), "box round trip in Angstrom");
  }

  // 1.0 and 29.0 Angstrom are 2.0 Angstrom apart through the boundary.
  const double positions[6] = {1.0, 5.0, 5.0, 29.0, 5.0, 5.0};
  require(rgpot_md_session_set_positions(owned.session, positions, 6, error,
                                         sizeof(error)) == 0,
          error);
  require(rgpot_md_session_initialize(owned.session, error, sizeof(error)) == 0,
          error);
  double potential = 0.0;
  double forces[6] = {};
  require(rgpot_md_session_get_forces(owned.session, forces, 6, &potential,
                                      error, sizeof(error)) == 0,
          error);
  const double expected_kj = 100.0 * std::pow(1.0 - 0.2 / 0.8, 2);
  require(near(potential, expected_kj * rgpot::md::kEvPerKj, 1.0e-9),
          "the image pair energy is missing: the box is not in Angstrom");
  require(forces[0] != 0.0 && near(forces[0], -forces[3], 1.0e-9),
          "the image pair has no force");
  double kinetic = 0.0;
  require(rgpot_md_session_get_energy(owned.session, nullptr, &kinetic, error,
                                      sizeof(error)) == 0,
          error);
  require(std::isfinite(kinetic) && kinetic >= 0.0, "get_energy kinetic");
}

// A free particle in a harmonic well: lambda = -F_n for a unit axis normal.
void check_constraint_force(const char *library) {
  OpenMM::System system;
  system.addParticle(12.0);
  auto *well = new OpenMM::CustomExternalForce("0.5*k*(x*x+y*y+z*z)");
  well->addGlobalParameter("k", 500.0);
  well->addParticle(0);
  system.addForce(well);
  Owned owned = open(library, xml_of(system));
  char error[512] = {};

  const double start[3] = {0.0, 0.7, 0.0};
  const double rest[3] = {0.0, 0.0, 0.0};
  require(rgpot_md_session_set_positions(owned.session, start, 3, error,
                                         sizeof(error)) == 0,
          error);
  require(rgpot_md_session_set_velocities(owned.session, rest, 3, error,
                                          sizeof(error)) == 0,
          error);
  const double normal[3] = {0.0, 1.0, 0.0};
  std::vector<double> lambda(4, -1.0);
  rgpot_md_langevin_request request{};
  request.struct_size = sizeof(request);
  request.kT = 0.02585;
  request.friction = 0.0;
  request.time_step = 1.0e-5;
  request.steps = 3;
  request.seed = 1;
  request.n3 = 3;
  request.plane_point = start;
  request.plane_normal = normal;
  rgpot_md_langevin_result result{};
  result.struct_size = sizeof(result);
  result.constraint_force = lambda.data();
  result.constraint_force_len = lambda.size();
  require(rgpot_md_session_run_langevin(owned.session, &request, &result, error,
                                        sizeof(error)) == 0,
          error);
  // F_y = -k y with k = 500 kJ/mol/nm^2 and y = 0.07 nm, and lambda = -F_y.
  const double expected = 500.0 * 0.07 * rgpot::md::kEvAPerKjNm;
  for (int step = 0; step < 3; ++step) {
    require(near(lambda[static_cast<std::size_t>(step)], expected, 1.0e-9),
            "constraint force per step");
  }
  require(lambda[3] == -1.0, "constraint force wrote past the steps");

  // A buffer shorter than the steps is refused, and so is a short struct.
  result.constraint_force_len = 2;
  require(rgpot_md_session_run_langevin(owned.session, &request, &result, error,
                                        sizeof(error)) != 0,
          "a short constraint buffer was accepted");
  result.constraint_force_len = lambda.size();
  request.struct_size = sizeof(request) - 1;
  require(rgpot_md_session_run_langevin(owned.session, &request, &result, error,
                                        sizeof(error)) != 0,
          "a short request was accepted");
  request.struct_size = sizeof(request);
  request.n3 = 6;
  require(rgpot_md_session_run_langevin(owned.session, &request, &result, error,
                                        sizeof(error)) != 0,
          "a mismatched dimension was accepted");
  request.n3 = 3;

  // The same engine without a plane reports no constraint force.
  request.plane_point = nullptr;
  request.plane_normal = nullptr;
  result.constraint_force = nullptr;
  result.constraint_force_len = 0;
  require(rgpot_md_session_run_langevin(owned.session, &request, &result, error,
                                        sizeof(error)) == 0,
          error);

  // Reseeding wants a normal of the right length.
  require(rgpot_md_session_reseed_velocities(owned.session, 0.02585, 3, normal,
                                             2, error, sizeof(error)) != 0,
          "a short normal was accepted by reseed_velocities");
}

// A vtable that stops at destroy has no optional callback: the session says
// so and does not read past the end.
int unsupported_set(void *, const double *, size_t, char *, size_t) { return 0; }
int unsupported_step(void *, double, double, double, const double *,
                     const double *, const double *, const double *, size_t,
                     size_t, size_t, uint64_t, uint64_t *, char *, size_t) {
  return 0;
}
int unsupported_nve(void *, double, size_t, char *, size_t) { return 0; }
size_t g_state_n3 = 0;
int unsupported_state(void *, double *, double *, double *, size_t n3, double *,
                      double *kinetic, char *err, size_t err_len) {
  g_state_n3 = n3;
  if (kinetic != nullptr) {
    *kinetic = 1.5;
  }
  if (n3 != 3 && err != nullptr && err_len > 0) {
    std::snprintf(err, err_len, "state buffers need three values per atom");
    return 1;
  }
  return 0;
}
int unsupported_masses(void *, double *masses, size_t n, char *, size_t) {
  for (size_t i = 0; i < n; ++i) {
    masses[i] = 1.0;
  }
  return 0;
}
void unsupported_destroy(void *) {}

void check_short_vtable() {
  rgpot_md_session_ops ops;
  std::memset(&ops, 0xff, sizeof(ops));
  ops.struct_size = offsetof(rgpot_md_session_ops, destroy) + sizeof(ops.destroy);
  ops.set_positions = unsupported_set;
  ops.set_velocities = unsupported_set;
  ops.step_langevin = unsupported_step;
  ops.step_nve = unsupported_nve;
  ops.get_state = unsupported_state;
  ops.get_masses = unsupported_masses;
  ops.destroy = unsupported_destroy;
  int token = 0;
  char error[512] = {};
  rgpot_md_session *session = rgpot_md_session_from_ops(&token, &ops, 1, error,
                                                       sizeof(error));
  require(session != nullptr, std::string("from_ops: ") + error);
  const double box[9] = {1, 0, 0, 0, 1, 0, 0, 0, 1};
  require(rgpot_md_session_set_periodic_box(session, box, error,
                                            sizeof(error)) != 0 &&
              std::strstr(error, "set_periodic_box") != nullptr,
          "set_periodic_box should be reported as unsupported");
  rgpot_md_langevin_request request{};
  request.struct_size = sizeof(request);
  request.kT = 1.0;
  request.time_step = 0.1;
  request.n3 = 3;
  rgpot_md_langevin_result result{};
  result.struct_size = sizeof(result);
  require(rgpot_md_session_run_langevin(session, &request, &result, error,
                                        sizeof(error)) != 0 &&
              std::strstr(error, "run_langevin") != nullptr,
          "run_langevin should be reported as unsupported");
  require(rgpot_md_session_initialize(session, error, sizeof(error)) == 0,
          "initialize needs no callback");
  rgpot_nlist_request nlist{};
  size_t count = 7;
  size_t needed = 7;
  require(rgpot_md_session_get_neighbors(session, &nlist, nullptr, &count,
                                         &needed, error, sizeof(error)) ==
                  RGPOT_MD_NLIST_UNSUPPORTED &&
              std::strstr(error, "neighbor queries") != nullptr &&
              count == 0 && needed == 0,
          "get_neighbors should be reported as unsupported");
  rgpot_nlist_soa pairs{};
  pairs.bytes = sizeof(pairs);
  require(rgpot_md_session_set_neighbors(session, &nlist, &pairs, 0, error,
                                         sizeof(error)) ==
                  RGPOT_MD_NLIST_UNSUPPORTED &&
              std::strstr(error, "supplied neighbors") != nullptr,
          "set_neighbors should be reported as unsupported");
  // An engine that checks the length of its buffers is told 3N even when
  // only the energies are asked for.
  double kinetic = 0.0;
  require(rgpot_md_session_get_energy(session, nullptr, &kinetic, error,
                                      sizeof(error)) == 0,
          std::string("get_energy: ") + error);
  require(g_state_n3 == 3 && kinetic == 1.5,
          "get_energy did not pass 3N to get_state");
  rgpot_md_session_destroy(session);

  ops.struct_size = offsetof(rgpot_md_session_ops, destroy);
  require(rgpot_md_session_from_ops(&token, &ops, 1, error, sizeof(error)) ==
              nullptr,
          "a vtable without destroy was accepted");
}

// OpenMM gives a NaN and no error for two atoms on one point. Every call that
// meets it reports it, and a failed run leaves the state it started from.
void check_not_finite(const char *library) {
  OpenMM::System system;
  system.addParticle(39.9);
  system.addParticle(39.9);
  auto *force = new OpenMM::NonbondedForce();
  force->addParticle(0.0, 0.34, 0.99);
  force->addParticle(0.0, 0.34, 0.99);
  system.addForce(force);
  const Owned owned = open(library, xml_of(system));
  char error[512] = {};
  const auto refused = [&](int status, const std::string &what) {
    require(status != 0 && std::strstr(error, "not finite") != nullptr,
            what + " accepted a state that is not finite: " + error);
  };
  const double start[6] = {1, 2, 3, 1, 2, 3};
  const double speed[6] = {0.5, 0, 0, 0.5, 0, 0};
  require(rgpot_md_session_set_positions(owned.session, start, 6, error,
                                         sizeof(error)) == 0 &&
              rgpot_md_session_set_velocities(owned.session, speed, 6, error,
                                              sizeof(error)) == 0,
          error);

  double potential = 0.0;
  double values[6] = {};
  refused(rgpot_md_session_initialize(owned.session, error, sizeof(error)),
          "initialize");
  refused(rgpot_md_session_get_energy(owned.session, &potential, nullptr, error,
                                      sizeof(error)),
          "get_energy");
  refused(rgpot_md_session_get_forces(owned.session, values, 6, nullptr, error,
                                      sizeof(error)),
          "get_forces");
  refused(rgpot_md_session_step_nve(owned.session, 0.001, 5, error,
                                    sizeof(error)),
          "step_nve");
  rgpot_md_langevin_request request{};
  request.struct_size = sizeof(request);
  request.kT = 0.02585;
  request.friction = 1.0;
  request.time_step = 0.001;
  request.steps = 5;
  request.n3 = 6;
  rgpot_md_langevin_result result{};
  result.struct_size = sizeof(result);
  refused(rgpot_md_session_run_langevin(owned.session, &request, &result, error,
                                        sizeof(error)),
          "run_langevin");

  double positions[6] = {};
  require(rgpot_md_session_get_positions(owned.session, positions, 6, error,
                                         sizeof(error)) == 0 &&
              rgpot_md_session_get_velocities(owned.session, values, 6, error,
                                              sizeof(error)) == 0,
          error);
  for (int i = 0; i < 6; ++i) {
    require(near(positions[i], start[i], 1.0e-12) &&
                near(values[i], speed[i], 1.0e-12),
            "a failed run changed the state");
  }
}

// A force that changes the box or the velocities would act in NVE steps and
// not in Langevin steps, so no session opens with one.
void check_refused_forces(const char *library) {
  using Membrane = OpenMM::MonteCarloMembraneBarostat;
  const std::vector<std::pair<std::string, OpenMM::Force *>> refused = {
      {"MonteCarloBarostat", new OpenMM::MonteCarloBarostat(1.0, 300.0)},
      {"MonteCarloAnisotropicBarostat",
       new OpenMM::MonteCarloAnisotropicBarostat(OpenMM::Vec3(1, 1, 1), 300.0)},
      {"MonteCarloMembraneBarostat",
       new Membrane(1.0, 0.0, 300.0, Membrane::XYIsotropic, Membrane::ZFree)},
      {"MonteCarloFlexibleBarostat",
       new OpenMM::MonteCarloFlexibleBarostat(1.0, 300.0)},
      {"AndersenThermostat", new OpenMM::AndersenThermostat(300.0, 1.0)},
      {"CMMotionRemover", new OpenMM::CMMotionRemover()},
  };
  for (const auto &[name, force] : refused) {
    OpenMM::System system;
    system.addParticle(12.0);
    auto *pair = new OpenMM::NonbondedForce();
    pair->addParticle(0.0, 0.3, 0.5);
    pair->setNonbondedMethod(OpenMM::NonbondedForce::CutoffPeriodic);
    pair->setCutoffDistance(0.9);
    system.addForce(pair);
    (void)open(library, xml_of(system));
    // A name of the user's own must not hide the kind of the force.
    force->setName("mine");
    system.addForce(force);
    const std::string xml = xml_of(system);
    char error[512] = {};
    rgpot_md_session *session =
        rgpot_md_session_create("openmm", library, xml.data(), xml.size(),
                                "Reference", error, sizeof(error));
    rgpot_md_session_destroy(session);
    require(session == nullptr, "a System with a " + name + " was accepted");
    require(std::strstr(error, ("the force " + name).c_str()) != nullptr &&
                std::strstr(error, "remove it") != nullptr,
            "the error does not name the " + name + ": " + error);
  }
}

// OpenMM's Reference platform leaves out pairs in a slanted cell, so a session
// refuses one there and keeps its state. CPU finds the pair of images.
void check_slanted_cells(const char *library) {
  OpenMM::System system;
  system.addParticle(10.0);
  system.addParticle(10.0);
  system.setDefaultPeriodicBoxVectors(OpenMM::Vec3(2.0, 0, 0),
                                      OpenMM::Vec3(0, 2.0, 0),
                                      OpenMM::Vec3(0, 0, 2.0));
  auto *pair = new OpenMM::CustomNonbondedForce("100*(1-r/rc)^2");
  pair->addGlobalParameter("rc", 0.8);
  pair->addParticle({});
  pair->addParticle({});
  pair->setNonbondedMethod(OpenMM::CustomNonbondedForce::CutoffPeriodic);
  pair->setCutoffDistance(0.8);
  system.addForce(pair);
  const std::string upright = xml_of(system);
  system.setDefaultPeriodicBoxVectors(OpenMM::Vec3(2.0, 0, 0),
                                      OpenMM::Vec3(0.9, 2.0, 0),
                                      OpenMM::Vec3(0.8, 0.5, 2.0));
  const std::string slanted = xml_of(system);
  const double cell[9] = {20.0, 0, 0, 9.0, 20.0, 0, 8.0, 5.0, 20.0};
  const char *reason = "leaves out pairs in a slanted cell";

  char error[512] = {};
  rgpot_md_session *refused =
      rgpot_md_session_create("openmm", library, slanted.data(), slanted.size(),
                              "Reference", error, sizeof(error));
  rgpot_md_session_destroy(refused);
  require(refused == nullptr && std::strstr(error, reason) != nullptr,
          std::string("Reference opened a slanted cell: ") + error);

  Owned reference = open(library, upright);
  for (const int k : {3, 6, 7}) {
    double tilted[9] = {20.0, 0, 0, 0, 20.0, 0, 0, 0, 20.0};
    tilted[k] = cell[k];
    error[0] = '\0';
    require(rgpot_md_session_set_periodic_box(reference.session, tilted, error,
                                              sizeof(error)) != 0 &&
                std::strstr(error, reason) != nullptr,
            std::string("Reference took a slanted cell: ") + error);
  }
  double kept[9] = {};
  require(rgpot_md_session_get_periodic_box(reference.session, kept, error,
                                            sizeof(error)) == 0 &&
              near(kept[0], 20.0, 1.0e-12) && kept[3] == 0.0 &&
              kept[6] == 0.0 && kept[7] == 0.0,
          "a refused cell changed the box");
  const double rounded[9] = {20.0, 0, 0, 1.0e-14, 20.0, 0, 0, 1.0e-14, 20.0};
  require(rgpot_md_session_set_periodic_box(reference.session, rounded, error,
                                            sizeof(error)) == 0,
          std::string("a tilt from rounding was refused: ") + error);

  // The atoms are 2.0 Angstrom apart through the image along c.
  const double positions[6] = {1.0, 1.0, 1.0, 9.0, 6.0, 19.0};
  for (const std::string &xml : {upright, slanted}) {
    Owned cpu = {rgpot_md_session_create("openmm", library, xml.data(),
                                         xml.size(), "CPU", error,
                                         sizeof(error))};
    double potential = 0.0;
    require(cpu.session != nullptr &&
                rgpot_md_session_set_periodic_box(cpu.session, cell, error,
                                                  sizeof(error)) == 0 &&
                rgpot_md_session_set_positions(cpu.session, positions, 6, error,
                                               sizeof(error)) == 0 &&
                rgpot_md_session_get_energy(cpu.session, &potential, nullptr,
                                            error, sizeof(error)) == 0,
            std::string("CPU in a slanted cell: ") + error);
    require(near(potential, 56.25 * rgpot::md::kEvPerKj, 1.0e-5),
            "CPU lost the image pair of a slanted cell");
  }
}

// Potentials and sessions made, used and freed on several threads at once.
void check_threads(const char *library) {
  char error[512] = {};
  rgpot_external_potential *first =
      rgpot_openmm_potential(library, 1.0, 8.0, 1.0, error, sizeof(error));
  require(first != nullptr, std::string("openmm constructor: ") + error);
  const int platforms = OpenMM::Platform::getNumPlatforms();

  OpenMM::System system;
  system.addParticle(12.0);
  system.addParticle(12.0);
  auto *charges = new OpenMM::NonbondedForce();
  charges->addParticle(1.0, 0.2, 0.5);
  charges->addParticle(-1.0, 0.2, 0.5);
  system.addForce(charges);
  const std::string xml = xml_of(system);

  std::atomic<int> failures{0};
  std::vector<std::thread> threads;
  for (int t = 0; t < 8; ++t) {
    threads.emplace_back([&, t] {
      const double xyz[6] = {0, 0, 0, 1.5, 0, 0};
      const int z[2] = {1, 1};
      const double box[9] = {20, 0, 0, 0, 20, 0, 0, 0, 20};
      for (int i = 0; i < 25; ++i) {
        char why[512] = {};
        if (t % 4 == 0) {
          rgpot_md_session *session = rgpot_md_session_create(
              "openmm", library, xml.data(), xml.size(), "CPU", why,
              sizeof(why));
          double potential = 0.0;
          failures += session == nullptr ||
                      rgpot_md_session_set_positions(session, xyz, 6, why,
                                                     sizeof(why)) != 0 ||
                      rgpot_md_session_get_energy(session, &potential, nullptr,
                                                  why, sizeof(why)) != 0;
          rgpot_md_session_destroy(session);
          continue;
        }
        rgpot_external_potential *pot =
            rgpot_openmm_potential(library, 1.0, 8.0, 1.0, why, sizeof(why));
        double energy = 0.0;
        double forces[6] = {};
        failures += pot == nullptr ||
                    rgpot_external_potential_energy_forces(
                        pot, xyz, z, 2, box, forces, &energy, why,
                        sizeof(why)) != 0 ||
                    !near(energy, -0.3203213355, 1.0e-6);
        rgpot_external_potential_free(pot);
      }
    });
  }
  for (std::thread &thread : threads) {
    thread.join();
  }
  rgpot_external_potential_free(first);
  require(failures == 0, "a potential or session failed beside other threads");
  require(OpenMM::Platform::getNumPlatforms() == platforms,
          "a new potential registered the OpenMM platforms again");
}

} // namespace

int main(int argc, char **argv) {
  try {
    require(argc == 2, "usage: test_openmm_abi <openmm-engine>");
    check_box_in_angstrom(argv[1]);
    check_constraint_force(argv[1]);
    check_short_vtable();
    check_not_finite(argv[1]);
    check_refused_forces(argv[1]);
    check_slanted_cells(argv[1]);
    check_threads(argv[1]);
    std::cout << "OpenMM session ABI checks passed\n";
    return EXIT_SUCCESS;
  } catch (const std::exception &failure) {
    std::cerr << failure.what() << '\n';
    return EXIT_FAILURE;
  }
}
