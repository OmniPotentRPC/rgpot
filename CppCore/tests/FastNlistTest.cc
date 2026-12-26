// MIT License
// Copyright 2023--present rgpot developers
//
// The pair list must match the fused scan's pair content.
// Energies and forces of LJ and Morse go through that list; a minimizer
// that saw a different force would take a different number of steps.
// The scan is plain multiplies and adds. This file is built with
// contraction off so those products stay in that form.

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <limits>
#include <sstream>
#include <string>
#include <vector>

#include <catch2/catch_all.hpp>

#include "rgpot/LennardJones/LJClusterPot.hpp"
#include "rgpot/LennardJones/LJPot.hpp"
#include "rgpot/Morse/MorsePot.hpp"
#include "rgpot/nlist/MinimumImage.hpp"
#include "rgpot/nlist/NeighbourList.hpp"
#include "rgpot/nlist/Neighbours.hpp"

using Catch::Matchers::WithinAbs;

namespace {

double max_abs(const std::vector<double> &a, const std::vector<double> &b) {
  double worst = 0.0;
  for (std::size_t i = 0; i < a.size(); ++i) {
    worst = std::max(worst, std::abs(a[i] - b[i]));
  }
  return worst;
}

void lj_accumulate(int32_t i, int32_t j, double dx, double dy, double dz,
                   double r2, double u0, double psi, double cutoff_u,
                   std::vector<double> &f, double &energy) {
  const double inv_r2 = 1.0 / r2;
  const double sr2 = (psi * psi) * inv_r2;
  const double a = sr2 * sr2 * sr2;
  const double b = 4.0 * u0 * a;
  energy += b * (a - 1.0) - cutoff_u;
  const double scale = 6.0 * b * inv_r2 * (2.0 * a - 1.0);
  f[3 * i] += scale * dx;
  f[3 * i + 1] += scale * dy;
  f[3 * i + 2] += scale * dz;
  f[3 * j] -= scale * dx;
  f[3 * j + 1] -= scale * dy;
  f[3 * j + 2] -= scale * dz;
}

void morse_accumulate(int32_t i, int32_t j, double dx, double dy, double dz,
                      double r2, double De, double a, double re, double shift,
                      std::vector<double> &f, double &energy) {
  const double r = std::sqrt(r2);
  const double gap = 1.0 - std::exp(-a * (r - re));
  energy += De * gap * gap - De - shift;
  const double scale = (2.0 * De * a) * gap * (gap - 1.0) / r;
  f[3 * i] += scale * dx;
  f[3 * i + 1] += scale * dy;
  f[3 * i + 2] += scale * dz;
  f[3 * j] -= scale * dx;
  f[3 * j + 1] -= scale * dy;
  f[3 * j + 2] -= scale * dz;
}

struct Oracle {
  double energy{0.0};
  std::vector<double> forces;
};

// One image of a pair. The displacement is r_j - r_i + S H, with H the
// cell whose rows are the lattice vectors.
struct ImageHit {
  std::int32_t i{0};
  std::int32_t j{0};
  int sa{0};
  int sb{0};
  int sc{0};
  double dx{0.0};
  double dy{0.0};
  double dz{0.0};
  double r2{0.0};
  double distance{0.0};
};

// Half list of an atom with one of its own images. The opposite shift is
// the same pair seen from the other side, so a negative shift sum is
// dropped, and a zero sum keeps the non-negative half of the (sb, sc)
// plane. The zero shift is the atom with itself and is not a pair.
bool keep_half_image(std::int32_t i, std::int32_t j, int sa, int sb, int sc) {
  if (i > j) {
    return false;
  }
  if (i < j) {
    return true;
  }
  const int sum = sa + sb + sc;
  if (sum < 0) {
    return false;
  }
  if (sum == 0 && (sc < 0 || (sc == 0 && sb < 0))) {
    return false;
  }
  return sa != 0 || sb != 0 || sc != 0;
}

// Largest |shift| on each axis that can still meet `search`. A periodic
// face of height h needs ceil(search / h) cells; a free axis has none.
void shift_limits(const double *box, const std::array<bool, 3> &periodic,
                  double search, int nmax[3]) {
  const double a[3] = {box[0], box[1], box[2]};
  const double b[3] = {box[3], box[4], box[5]};
  const double c[3] = {box[6], box[7], box[8]};
  const double bx[3] = {b[1] * c[2] - b[2] * c[1], b[2] * c[0] - b[0] * c[2],
                        b[0] * c[1] - b[1] * c[0]};
  const double cx[3] = {c[1] * a[2] - c[2] * a[1], c[2] * a[0] - c[0] * a[2],
                        c[0] * a[1] - c[1] * a[0]};
  const double ax[3] = {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2],
                        a[0] * b[1] - a[1] * b[0]};
  const double vol = std::fabs(a[0] * bx[0] + a[1] * bx[1] + a[2] * bx[2]);
  const double nb = std::sqrt(bx[0] * bx[0] + bx[1] * bx[1] + bx[2] * bx[2]);
  const double nc = std::sqrt(cx[0] * cx[0] + cx[1] * cx[1] + cx[2] * cx[2]);
  const double na = std::sqrt(ax[0] * ax[0] + ax[1] * ax[1] + ax[2] * ax[2]);
  const double height[3] = {nb > 0.0 ? vol / nb : 0.0,
                            nc > 0.0 ? vol / nc : 0.0,
                            na > 0.0 ? vol / na : 0.0};
  for (int k = 0; k < 3; ++k) {
    if (!periodic[static_cast<std::size_t>(k)] || !(height[k] > 0.0) ||
        !(search > 0.0)) {
      nmax[k] = 0;
    } else {
      nmax[k] = static_cast<int>(std::ceil(search / height[k]));
    }
  }
}

double shortest_periodic_face(const double *box,
                              const std::array<bool, 3> &periodic) {
  const double a[3] = {box[0], box[1], box[2]};
  const double b[3] = {box[3], box[4], box[5]};
  const double c[3] = {box[6], box[7], box[8]};
  const double bx[3] = {b[1] * c[2] - b[2] * c[1], b[2] * c[0] - b[0] * c[2],
                        b[0] * c[1] - b[1] * c[0]};
  const double cx[3] = {c[1] * a[2] - c[2] * a[1], c[2] * a[0] - c[0] * a[2],
                        c[0] * a[1] - c[1] * a[0]};
  const double ax[3] = {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2],
                        a[0] * b[1] - a[1] * b[0]};
  const double vol = std::fabs(a[0] * bx[0] + a[1] * bx[1] + a[2] * bx[2]);
  const double nb = std::sqrt(bx[0] * bx[0] + bx[1] * bx[1] + bx[2] * bx[2]);
  const double nc = std::sqrt(cx[0] * cx[0] + cx[1] * cx[1] + cx[2] * cx[2]);
  const double na = std::sqrt(ax[0] * ax[0] + ax[1] * ax[1] + ax[2] * ax[2]);
  const double height[3] = {nb > 0.0 ? vol / nb : 0.0,
                            nc > 0.0 ? vol / nc : 0.0,
                            na > 0.0 ? vol / na : 0.0};
  double shortest = 0.0;
  bool any = false;
  for (int k = 0; k < 3; ++k) {
    if (!periodic[static_cast<std::size_t>(k)] || !(height[k] > 0.0)) {
      continue;
    }
    if (!any || height[k] < shortest) {
      shortest = height[k];
      any = true;
    }
  }
  return any ? shortest : 0.0;
}

enum class CutRule { Strict, Inclusive };

// Scan adds each lattice component in turn. That is the displacement the
// pair energies accumulate. Stored adds the shift as one sum and then the
// separation, which is the length a stored table keeps.
enum class Displace { Scan, Stored };

void place_image(ImageHit &hit, const std::vector<double> &pos,
                 const double *box, Displace how) {
  const std::size_t i = static_cast<std::size_t>(hit.i);
  const std::size_t j = static_cast<std::size_t>(hit.j);
  if (how == Displace::Scan) {
    hit.dx = (pos[3 * j] - pos[3 * i]) + static_cast<double>(hit.sa) * box[0] +
             static_cast<double>(hit.sb) * box[3] +
             static_cast<double>(hit.sc) * box[6];
    hit.dy = (pos[3 * j + 1] - pos[3 * i + 1]) +
             static_cast<double>(hit.sa) * box[1] +
             static_cast<double>(hit.sb) * box[4] +
             static_cast<double>(hit.sc) * box[7];
    hit.dz = (pos[3 * j + 2] - pos[3 * i + 2]) +
             static_cast<double>(hit.sa) * box[2] +
             static_cast<double>(hit.sb) * box[5] +
             static_cast<double>(hit.sc) * box[8];
    hit.r2 = (hit.dx * hit.dx + hit.dy * hit.dy) + hit.dz * hit.dz;
    return;
  }
  hit.dx = pos[3 * j] - pos[3 * i];
  hit.dy = pos[3 * j + 1] - pos[3 * i + 1];
  hit.dz = pos[3 * j + 2] - pos[3 * i + 2];
  hit.dx += static_cast<double>(hit.sa) * box[0] +
            static_cast<double>(hit.sb) * box[3] +
            static_cast<double>(hit.sc) * box[6];
  hit.dy += static_cast<double>(hit.sa) * box[1] +
            static_cast<double>(hit.sb) * box[4] +
            static_cast<double>(hit.sc) * box[7];
  hit.dz += static_cast<double>(hit.sa) * box[2] +
            static_cast<double>(hit.sb) * box[5] +
            static_cast<double>(hit.sc) * box[8];
  hit.r2 = hit.dx * hit.dx + hit.dy * hit.dy + hit.dz * hit.dz;
}

// Every image whose distance meets `rule`, for a half list. Strict keeps
// distance strictly below the cutoff, which is what the stored list keeps.
// Inclusive keeps the cutoff itself, which is what the pair energies use.
std::vector<ImageHit> images_within(const std::vector<double> &pos,
                                    const double *box,
                                    const std::array<bool, 3> &periodic,
                                    double cutoff, CutRule rule, Displace how) {
  const std::size_t n = pos.size() / 3;
  int nmax[3];
  shift_limits(box, periodic, cutoff, nmax);
  const double cut2 = cutoff * cutoff;
  std::vector<ImageHit> out;
  for (std::size_t i = 0; i < n; ++i) {
    for (std::size_t j = i; j < n; ++j) {
      for (int sa = -nmax[0]; sa <= nmax[0]; ++sa) {
        for (int sb = -nmax[1]; sb <= nmax[1]; ++sb) {
          for (int sc = -nmax[2]; sc <= nmax[2]; ++sc) {
            const auto ii = static_cast<std::int32_t>(i);
            const auto jj = static_cast<std::int32_t>(j);
            if (!keep_half_image(ii, jj, sa, sb, sc)) {
              continue;
            }
            ImageHit hit;
            hit.i = ii;
            hit.j = jj;
            hit.sa = sa;
            hit.sb = sb;
            hit.sc = sc;
            place_image(hit, pos, box, how);
            if (!(hit.r2 > 0.0)) {
              continue;
            }
            const bool inside =
                rule == CutRule::Strict ? hit.r2 < cut2 : hit.r2 <= cut2;
            if (!inside) {
              continue;
            }
            hit.distance = std::sqrt(hit.r2);
            out.push_back(hit);
          }
        }
      }
    }
  }
  return out;
}

bool image_less(const ImageHit &a, const ImageHit &b) {
  if (a.i != b.i) {
    return a.i < b.i;
  }
  if (a.j != b.j) {
    return a.j < b.j;
  }
  if (a.sa != b.sa) {
    return a.sa < b.sa;
  }
  if (a.sb != b.sb) {
    return a.sb < b.sb;
  }
  return a.sc < b.sc;
}

// The double loop and the walk name the same pairs. The walk loads
// linkcell for every size. Shifts and distances are the values of the
// loop, so a missing image or a flipped shift fails here rather than as
// a small energy error.
void require_linkcell_pairs(const std::vector<double> &pos, const double *box,
                            const std::array<bool, 3> &periodic,
                            double cutoff) {
  auto ref = images_within(pos, box, periodic, cutoff, CutRule::Strict,
                           Displace::Stored);
  rgpot::nlist::Query query;
  query.cutoff = cutoff;
  query.periodic = periodic;
  query.cut = rgpot::nlist::Cut::Strict;
  query.fields.vectors = false;
  rgpot::nlist::Walk walk(pos.data(), pos.size() / 3, box, query);
  constexpr std::size_t cap = 256;
  std::vector<std::int32_t> first(cap);
  std::vector<std::int32_t> second(cap);
  std::vector<std::int32_t> shift(cap * 3);
  std::vector<double> distance(cap);
  std::vector<ImageHit> got;
  bool done = false;
  while (!done) {
    rgpot::nlist::Buffers buf{first, second, shift, {}, distance, {}};
    const std::size_t nwrite = walk.pull(buf, done);
    for (std::size_t p = 0; p < nwrite; ++p) {
      ImageHit hit;
      hit.i = first[p];
      hit.j = second[p];
      hit.sa = shift[3 * p];
      hit.sb = shift[3 * p + 1];
      hit.sc = shift[3 * p + 2];
      hit.distance = distance[p];
      got.push_back(hit);
    }
  }
  std::sort(ref.begin(), ref.end(), image_less);
  std::sort(got.begin(), got.end(), image_less);
  REQUIRE(got.size() == ref.size());
  for (std::size_t p = 0; p < ref.size(); ++p) {
    REQUIRE(got[p].i == ref[p].i);
    REQUIRE(got[p].j == ref[p].j);
    REQUIRE(got[p].sa == ref[p].sa);
    REQUIRE(got[p].sb == ref[p].sb);
    REQUIRE(got[p].sc == ref[p].sc);
    REQUIRE(got[p].distance == ref[p].distance);
  }
}

Oracle lj_oracle(const std::vector<double> &pos, const double *box,
                 const std::array<bool, 3> &periodic, double cutoff) {
  Oracle out;
  out.forces.assign(pos.size(), 0.0);
  const double a = std::pow(1.0 / cutoff, 6.0);
  const double shift = 4.0 * a * (a - 1.0);
  for (const ImageHit &hit : images_within(
           pos, box, periodic, cutoff, CutRule::Inclusive, Displace::Scan)) {
    lj_accumulate(hit.i, hit.j, -hit.dx, -hit.dy, -hit.dz, hit.r2, 1.0, 1.0,
                  shift, out.forces, out.energy);
  }
  return out;
}

Oracle morse_oracle(const std::vector<double> &pos, const double *box,
                    double cutoff) {
  Oracle out;
  out.forces.assign(pos.size(), 0.0);
  const double De = 0.7102, a = 1.6047, re = 2.897;
  const double gap = 1.0 - std::exp(-a * (cutoff - re));
  const double shift = De * gap * gap - De;
  const std::array<bool, 3> periodic{{true, true, true}};
  for (const ImageHit &hit : images_within(
           pos, box, periodic, cutoff, CutRule::Inclusive, Displace::Scan)) {
    morse_accumulate(hit.i, hit.j, -hit.dx, -hit.dy, -hit.dz, hit.r2, De, a, re,
                     shift, out.forces, out.energy);
  }
  return out;
}

// Pair energies are reduced in eight partial sums per atom, the same
// tree on every instruction set. The 343-atom Pt island contributes
// about 3e4 Morse terms. That blocked total differs from this
// sequential scan by about 2e-11, on both the hardware-FMA path and
// the software product, while the forces still agree to 1e-14. A
// missing neighbour is a few tenths of an eV, so the wider energy
// bound still rejects a wrong list.
constexpr double kPtMorseEnergy = 1e-9;

void require_close(double energy, const std::vector<double> &forces,
                   const Oracle &ref, double energy_abs = 1e-12) {
  REQUIRE_THAT(energy - ref.energy, WithinAbs(0.0, energy_abs));
  REQUIRE_THAT(max_abs(forces, ref.forces), WithinAbs(0.0, 1e-12));
}

std::vector<double> slab() {
  // 16 atoms. Two sit across the x boundary so the minimum image is the
  // short one, and the z span is longer than the cutoff.
  std::vector<double> pos;
  for (int i = 0; i < 14; ++i) {
    const double t = static_cast<double>(i);
    pos.push_back(std::fmod(t * 1.7, 18.0));
    pos.push_back(std::fmod(t * 2.3, 18.0));
    pos.push_back(4.0 + 0.15 * t);
  }
  pos.insert(pos.end(), {0.15, 9.0, 6.0, 17.6, 9.2, 6.4});
  return pos;
}

bool load_con(const std::string &path, std::vector<double> &pos,
              double box[9]) {
  std::ifstream in(path);
  if (!in) {
    return false;
  }
  std::string line;
  std::getline(in, line);
  double lx = 0, ly = 0, lz = 0, a = 0, b = 0, c = 0;
  in >> lx >> ly >> lz >> a >> b >> c;
  int ntypes = 0, nat = 0;
  in >> ntypes >> nat;
  if (nat < 1) {
    return false;
  }
  std::getline(in, line);
  while (std::getline(in, line)) {
    if (line.find("Coordinates of Component") != std::string::npos) {
      break;
    }
  }
  pos.assign(static_cast<std::size_t>(nat) * 3, 0.0);
  for (int i = 0; i < nat; ++i) {
    int fixed = 0, idx = 0;
    if (!(in >> pos[3 * i] >> pos[3 * i + 1] >> pos[3 * i + 2] >> fixed >>
          idx)) {
      return false;
    }
  }
  box[0] = lx;
  box[1] = 0;
  box[2] = 0;
  box[3] = 0;
  box[4] = ly;
  box[5] = 0;
  box[6] = 0;
  box[7] = 0;
  box[8] = lz;
  return true;
}

bool load_xyz(const std::string &path, std::vector<double> &pos) {
  std::ifstream in(path);
  if (!in) {
    return false;
  }
  pos.clear();
  double x = 0, y = 0, z = 0;
  while (in >> x >> y >> z) {
    pos.push_back(x);
    pos.push_back(y);
    pos.push_back(z);
  }
  return !pos.empty() && pos.size() % 3 == 0;
}

} // namespace

// The water-H entry points are part of the Fortran kernels.
#ifdef RGPOT_HAS_FORTRAN_POTS
extern "C" int rgpot_water_h_force(int natoms, const double *positions,
                                   const int *atomic_numbers,
                                   const double *cell, double *forces,
                                   double *energy);
#endif

TEST_CASE("LJPot matches the fused scan on a wrapping slab",
          "[fastnlist][lj]") {
  const auto base = slab();
  const double box[9] = {18, 0, 0, 0, 18, 0, 0, 0, 30};
  rgpot::LJPot pot(rgpot::LJConfig{.cutoff = 6.0});
  const std::vector<int> types(base.size() / 3, 1);
  std::vector<double> pos = base;
  std::vector<double> forces(base.size(), 0.0);

  for (int step = 0; step < 4; ++step) {
    if (step > 0) {
      for (std::size_t k = 0; k < pos.size(); k += 3) {
        const double idx = static_cast<double>(k / 3);
        pos[k] = base[k] + 0.02 * std::sin(0.3 * step + idx);
        pos[k + 1] = base[k + 1] + 0.02 * std::sin(0.4 * step + idx);
        pos[k + 2] = base[k + 2] + 0.02 * std::sin(0.5 * step + idx);
      }
    }
    rgpot::ForceInput in{.nAtoms = pos.size() / 3,
                         .pos = pos.data(),
                         .atmnrs = types.data(),
                         .box = box};
    rgpot::ForceOut out{.F = forces.data(), .energy = 0.0, .variance = 0.0};
    pot.forceImpl(in, &out);
    const auto ref = lj_oracle(pos, box, {{true, true, true}}, 6.0);
    require_close(out.energy, forces, ref);
  }
}

TEST_CASE("MorsePot matches the fused scan across the cell boundary",
          "[fastnlist][morse]") {
  const auto pos = slab();
  const double box[9] = {20, 0, 0, 0, 20, 0, 0, 0, 30};
  rgpot::MorsePot pot;
  const std::vector<int> types(pos.size() / 3, 78);
  std::vector<double> forces(pos.size(), 0.0);
  rgpot::ForceInput in{.nAtoms = pos.size() / 3,
                       .pos = pos.data(),
                       .atmnrs = types.data(),
                       .box = box};
  rgpot::ForceOut out{.F = forces.data(), .energy = 0.0, .variance = 0.0};
  pot.forceImpl(in, &out);
  const auto ref = morse_oracle(pos, box, 9.5);
  require_close(out.energy, forces, ref);

  // Warm reuse: a second evaluation of the same geometry must not move
  // the energy. That is the cached minimage walk, not a second search
  // with a different pair set.
  rgpot::ForceOut again{.F = forces.data(), .energy = 0.0, .variance = 0.0};
  pot.forceImpl(in, &again);
  REQUIRE_THAT(again.energy - out.energy, WithinAbs(0.0, 0.0));
}

TEST_CASE("LJClusterPot matches the fused scan with open boundaries",
          "[fastnlist][ljcluster]") {
  const auto pos = slab();
  const double box[9] = {100, 0, 0, 0, 100, 0, 0, 0, 100};
  rgpot::LJClusterPot pot(rgpot::LJClusterConfig{.cutoff = 6.0});
  const std::vector<int> types(pos.size() / 3, 1);
  std::vector<double> forces(pos.size(), 0.0);
  rgpot::ForceInput in{.nAtoms = pos.size() / 3,
                       .pos = pos.data(),
                       .atmnrs = types.data(),
                       .box = box};
  rgpot::ForceOut out{.F = forces.data(), .energy = 0.0, .variance = 0.0};
  pot.forceImpl(in, &out);
  const auto ref = lj_oracle(pos, box, {{false, false, false}}, 6.0);
  require_close(out.energy, forces, ref);
}

TEST_CASE("Partial periodic list matches the fused scan", "[fastnlist]") {
  const auto base = slab();
  const double box[9] = {18, 0, 0, 0, 18, 0, 0, 0, 30};
  const std::array<bool, 3> periodic{{true, true, false}};
  const double cutoff = 6.0;

  auto run = [&](const std::vector<double> &pos) {
    double energy = 0.0;
    std::vector<double> forces(pos.size(), 0.0);
    rgpot::nlist::Neighbours found;
    rgpot::nlist::Spec spec;
    spec.cutoff = cutoff;
    spec.skin = 1.0;
    spec.periodic = periodic;
    spec.image = rgpot::nlist::Image::Round;
    spec.mode = rgpot::nlist::Mode::Stored;
    found.update(pos.data(), pos.size() / 3, box, spec);
    const double cutoff2 = cutoff * cutoff;
    found.forDirected(0, static_cast<std::int64_t>(pos.size() / 3),
                      [&](std::int32_t i, std::int32_t j, double dx, double dy,
                          double dz, double r2) {
                        if (i < j && r2 <= cutoff2) {
                          lj_accumulate(i, j, dx, dy, dz, r2, 1.0, 1.0, 0.0,
                                        forces, energy);
                        }
                      });
    const auto ref = lj_oracle(pos, box, periodic, cutoff);
    // The oracle subtracts the cutoff shift. This direct walk does not,
    // so compare forces only: the shift is a constant on every in-cutoff
    // pair and does not change the force.
    REQUIRE_THAT(max_abs(forces, ref.forces), WithinAbs(0.0, 1e-12));
    (void)energy;
  };

  run(base);
  std::vector<double> moved = base;
  for (std::size_t k = 0; k < moved.size(); ++k) {
    moved[k] += 0.02 * std::sin(0.2 * static_cast<double>(k));
  }
  run(moved);
}

TEST_CASE("A skewed cell uses the general minimum image", "[fastnlist]") {
  const auto pos = slab();
  const double box[9] = {18, 0.4, 0, 0, 18, 0, 0, 0.2, 30};
  rgpot::LJPot pot(rgpot::LJConfig{.cutoff = 6.0});
  const std::vector<int> types(pos.size() / 3, 1);
  std::vector<double> forces(pos.size(), 0.0);
  rgpot::ForceInput in{.nAtoms = pos.size() / 3,
                       .pos = pos.data(),
                       .atmnrs = types.data(),
                       .box = box};
  rgpot::ForceOut out{.F = forces.data(), .energy = 0.0, .variance = 0.0};
  pot.forceImpl(in, &out);
  // Off-diagonal box entries take MinimumImage, the same fold the pair
  // list uses. The diagonal fused scan is the orthorhombic path.
  Oracle ref;
  ref.forces.assign(pos.size(), 0.0);
  const double cutoff = 6.0;
  const double a6 = std::pow(1.0 / cutoff, 6.0);
  const double shift = 4.0 * a6 * (a6 - 1.0);
  const rgpot::nlist::MinimumImage image(box, {{true, true, true}});
  const std::size_t n = pos.size() / 3;
  const double cutoff2 = cutoff * cutoff;
  for (std::size_t i = 0; i < n; ++i) {
    for (std::size_t j = i + 1; j < n; ++j) {
      double dx = pos[3 * i] - pos[3 * j];
      double dy = pos[3 * i + 1] - pos[3 * j + 1];
      double dz = pos[3 * i + 2] - pos[3 * j + 2];
      image.fold(dx, dy, dz);
      const double r2 = (dx * dx + dy * dy) + dz * dz;
      if (r2 <= cutoff2 && r2 > 0.0) {
        lj_accumulate(static_cast<int32_t>(i), static_cast<int32_t>(j), dx, dy,
                      dz, r2, 1.0, 1.0, shift, ref.forces, ref.energy);
      }
    }
  }
  require_close(out.energy, forces, ref);
}

TEST_CASE("A wide cell matches the fused scan", "[fastnlist][linkcell]") {
  // 5x5x5 lattice, 25 A box, 6 A cutoff: more than three cutoffs fit in
  // the box, so the list comes from the bins.
  std::vector<double> pos;
  for (int i = 0; i < 5; ++i) {
    for (int j = 0; j < 5; ++j) {
      for (int k = 0; k < 5; ++k) {
        pos.push_back((i + 0.5) * 5.0);
        pos.push_back((j + 0.5) * 5.0);
        pos.push_back((k + 0.5) * 5.0);
      }
    }
  }
  const double box[9] = {25, 0, 0, 0, 25, 0, 0, 0, 25};
  const std::size_t n = pos.size() / 3;
  rgpot::LJPot pot(rgpot::LJConfig{.cutoff = 6.0});
  const std::vector<int> types(n, 1);
  std::vector<double> forces(pos.size(), 0.0);
  rgpot::ForceInput in{
      .nAtoms = n, .pos = pos.data(), .atmnrs = types.data(), .box = box};
  rgpot::ForceOut out{.F = forces.data(), .energy = 0.0, .variance = 0.0};
  pot.forceImpl(in, &out);
  const auto ref = lj_oracle(pos, box, {{true, true, true}}, 6.0);
  require_close(out.energy, forces, ref);

  std::vector<double> moved = pos;
  for (std::size_t a = 0; a < n; ++a) {
    moved[3 * a] += 0.02 * std::sin(0.3 * static_cast<double>(a));
  }
  rgpot::ForceInput moved_in{
      .nAtoms = n, .pos = moved.data(), .atmnrs = types.data(), .box = box};
  pot.forceImpl(moved_in, &out);
  const auto moved_ref = lj_oracle(moved, box, {{true, true, true}}, 6.0);
  require_close(out.energy, forces, moved_ref);
}

TEST_CASE("A narrow cell past the old pair cap is every unordered pair",
          "[fastnlist]") {
  // The client bridge places 10k atoms in a 10 A box under the default
  // Lennard-Jones cutoff of 15 A. A count just above the old 4096 guard
  // is enough: that cell is one bin, and every pair is a candidate.
  constexpr int n = 4100;
  std::vector<double> pos;
  pos.reserve(static_cast<std::size_t>(n) * 3);
  for (int i = 0; i < n; ++i) {
    const double t = static_cast<double>(i);
    pos.push_back(std::fmod(t * 0.37, 10.0));
    pos.push_back(std::fmod(t * 0.53, 10.0));
    pos.push_back(std::fmod(t * 0.71, 10.0));
  }
  const double box[9] = {10, 0, 0, 0, 10, 0, 0, 0, 10};
  rgpot::nlist::Neighbours found;
  rgpot::nlist::Spec spec;
  spec.cutoff = 15.0;
  spec.mode = rgpot::nlist::Mode::Stored;
  found.update(pos.data(), static_cast<std::size_t>(n), box, spec);
  std::size_t visited = 0;
  const double cutoff2 = 15.0 * 15.0;
  found.forDirected(
      0, n,
      [&](std::int32_t i, std::int32_t j, double, double, double, double r2) {
        if (i < j && r2 <= cutoff2) {
          ++visited;
        }
      });
  REQUIRE(visited ==
          static_cast<std::size_t>(n) * static_cast<std::size_t>(n - 1) / 2);
}

TEST_CASE("Optbench LJ clusters and the Pt island match the fused scan",
          "[fastnlist][optbench]") {
  std::vector<double> lj38;
  double box38[9]{};
  REQUIRE(load_con("benchmarks/data/lj38.con", lj38, box38));
  REQUIRE(lj38.size() / 3 == 38);
  rgpot::LJClusterPot lj(rgpot::LJClusterConfig{.cutoff = 15.0});
  const std::vector<int> h(lj38.size() / 3, 1);
  std::vector<double> forces(lj38.size(), 0.0);
  rgpot::ForceInput in{.nAtoms = lj38.size() / 3,
                       .pos = lj38.data(),
                       .atmnrs = h.data(),
                       .box = box38};
  rgpot::ForceOut out{.F = forces.data(), .energy = 0.0, .variance = 0.0};
  lj.forceImpl(in, &out);
  const auto ref38 = lj_oracle(lj38, box38, {{false, false, false}}, 15.0);
  require_close(out.energy, forces, ref38);
  REQUIRE_THAT(out.energy, WithinAbs(67118.522074988403, 0.0));

  std::vector<double> lj75;
  REQUIRE(load_xyz("benchmarks/data/lj75.xyz", lj75));
  REQUIRE(lj75.size() / 3 == 75);
  const double box100[9] = {100, 0, 0, 0, 100, 0, 0, 0, 100};
  forces.assign(lj75.size(), 0.0);
  const std::vector<int> h75(lj75.size() / 3, 1);
  rgpot::ForceInput in75{.nAtoms = lj75.size() / 3,
                         .pos = lj75.data(),
                         .atmnrs = h75.data(),
                         .box = box100};
  out.F = forces.data();
  lj.forceImpl(in75, &out);
  require_close(out.energy, forces,
                lj_oracle(lj75, box100, {{false, false, false}}, 15.0));
  REQUIRE_THAT(out.energy, WithinAbs(22735480889.731754, 0.0));

  std::vector<double> lj150;
  REQUIRE(load_xyz("benchmarks/data/lj150.xyz", lj150));
  REQUIRE(lj150.size() / 3 == 150);
  forces.assign(lj150.size(), 0.0);
  const std::vector<int> h150(lj150.size() / 3, 1);
  rgpot::ForceInput in150{.nAtoms = lj150.size() / 3,
                          .pos = lj150.data(),
                          .atmnrs = h150.data(),
                          .box = box100};
  out.F = forces.data();
  lj.forceImpl(in150, &out);
  require_close(out.energy, forces,
                lj_oracle(lj150, box100, {{false, false, false}}, 15.0));
  REQUIRE_THAT(out.energy, WithinAbs(152095727010.16843, 0.0));

  std::vector<double> pt;
  double boxpt[9]{};
  REQUIRE(load_con("benchmarks/data/pt-island.con", pt, boxpt));
  REQUIRE(pt.size() / 3 == 343);
  rgpot::MorsePot morse;
  forces.assign(pt.size(), 0.0);
  const std::vector<int> zpt(pt.size() / 3, 78);
  rgpot::ForceInput inpt{.nAtoms = pt.size() / 3,
                         .pos = pt.data(),
                         .atmnrs = zpt.data(),
                         .box = boxpt};
  out.F = forces.data();
  morse.forceImpl(inpt, &out);
  require_close(out.energy, forces, morse_oracle(pt, boxpt, 9.5),
                kPtMorseEnergy);
  REQUIRE_THAT(out.energy, WithinAbs(-1775.7911601735484, kPtMorseEnergy));
  rgpot::ForceOut again{.F = forces.data(), .energy = 0.0, .variance = 0.0};
  morse.forceImpl(inpt, &again);
  REQUIRE_THAT(again.energy - out.energy, WithinAbs(0.0, 0.0));
}

#ifdef RGPOT_HAS_FORTRAN_POTS
TEST_CASE("Water plus H wraps every leg", "[fastnlist][water]") {
  constexpr int nmol = 2;
  constexpr int nat = 3 * nmol + 1;
  std::vector<double> pos(3 * nat, 0.0);
  std::vector<int> z(nat, 1);
  const double roh = 0.9572;
  const double half = 0.5 * 104.52 * std::acos(-1.0) / 180.0;
  const double armx = roh * std::sin(half);
  const double army = roh * std::cos(half);
  for (int m = 0; m < nmol; ++m) {
    const double ox = 3.0 + m * 3.2;
    const int h1 = 2 * m;
    const int h2 = 2 * m + 1;
    const int o = 2 * nmol + m;
    pos[3 * h1] = ox + armx;
    pos[3 * h1 + 1] = 3.0 + army;
    pos[3 * h1 + 2] = 3.0;
    pos[3 * h2] = ox - armx;
    pos[3 * h2 + 1] = 3.0 + army;
    pos[3 * h2 + 2] = 3.0;
    pos[3 * o] = ox;
    pos[3 * o + 1] = 3.0;
    pos[3 * o + 2] = 3.0;
    z[o] = 8;
  }
  pos[3 * (nat - 1)] = 8.0;
  pos[3 * (nat - 1) + 1] = 4.0;
  pos[3 * (nat - 1) + 2] = 3.2;
  const double cell[9] = {12, 0, 0, 0, 12, 0, 0, 0, 12};
  std::vector<double> forces(pos.size(), 0.0);
  double energy = 0.0;
  REQUIRE(rgpot_water_h_force(nat, pos.data(), z.data(), cell, forces.data(),
                              &energy) == 0);
  double again = 0.0;
  REQUIRE(rgpot_water_h_force(nat, pos.data(), z.data(), cell, forces.data(),
                              &again) == 0);
  REQUIRE_THAT(again - energy, WithinAbs(0.0, 0.0));
  // A zero cell is the isolated molecule. The same coordinates must
  // still return a finite energy, and a second call must agree.
  const double open_cell[9] = {0, 0, 0, 0, 0, 0, 0, 0, 0};
  double isolated = 0.0;
  REQUIRE(rgpot_water_h_force(nat, pos.data(), z.data(), open_cell,
                              forces.data(), &isolated) == 0);
  double isolated_again = 0.0;
  REQUIRE(rgpot_water_h_force(nat, pos.data(), z.data(), open_cell,
                              forces.data(), &isolated_again) == 0);
  REQUIRE_THAT(isolated_again - isolated, WithinAbs(0.0, 0.0));
  REQUIRE(std::isfinite(isolated));
}
#endif

TEST_CASE("A rigid shift keeps the Pt list", "[fastnlist][morse]") {
  std::vector<double> base;
  double box[9]{};
  REQUIRE(load_con("benchmarks/data/pt-island.con", base, box));
  rgpot::MorsePot pot;
  const std::vector<int> z(base.size() / 3, 78);
  std::vector<double> forces(base.size(), 0.0);
  rgpot::ForceInput in{.nAtoms = base.size() / 3,
                       .pos = base.data(),
                       .atmnrs = z.data(),
                       .box = box};
  rgpot::ForceOut out{.F = forces.data(), .energy = 0.0, .variance = 0.0};
  pot.forceImpl(in, &out);
  const double built = out.energy;

  std::vector<double> shifted = base;
  for (std::size_t k = 0; k < shifted.size(); k += 3) {
    shifted[k] += 2.0;
  }
  rgpot::ForceInput in_shift{.nAtoms = shifted.size() / 3,
                             .pos = shifted.data(),
                             .atmnrs = z.data(),
                             .box = box};
  pot.forceImpl(in_shift, &out);
  require_close(out.energy, forces, morse_oracle(shifted, box, 9.5),
                kPtMorseEnergy);
  REQUIRE_THAT(out.energy - built, WithinAbs(0.0, 0.0));

  std::vector<double> pulled = base;
  pulled[0] += 2.0;
  pulled[1] -= 1.5;
  rgpot::ForceInput in_pull{.nAtoms = pulled.size() / 3,
                            .pos = pulled.data(),
                            .atmnrs = z.data(),
                            .box = box};
  pot.forceImpl(in_pull, &out);
  require_close(out.energy, forces, morse_oracle(pulled, box, 9.5),
                kPtMorseEnergy);
}

TEST_CASE("A non-rigid move inside the skin matches a fresh scan",
          "[fastnlist][lj]") {
  // Skin is 1 A. Atom 0 moves 0.6 A, past half a skin, and atom 1 moves
  // the other way. The displacement cloud's diagonal stays under the skin,
  // so a cached list is still the right pair set.
  const double box[9] = {36, 0, 0, 0, 36, 0, 0, 0, 36};
  std::vector<double> base = {0,  0,  0,  5.5, 0, 0, 0, 5.5, 0,
                              10, 10, 10, 20,  1, 1, 1, 20,  2};
  rgpot::LJPot pot(rgpot::LJConfig{.cutoff = 6.0});
  const std::vector<int> types(base.size() / 3, 1);
  std::vector<double> forces(base.size(), 0.0);
  rgpot::ForceInput in{.nAtoms = base.size() / 3,
                       .pos = base.data(),
                       .atmnrs = types.data(),
                       .box = box};
  rgpot::ForceOut out{.F = forces.data(), .energy = 0.0, .variance = 0.0};
  pot.forceImpl(in, &out);
  require_close(out.energy, forces,
                lj_oracle(base, box, {{true, true, true}}, 6.0));

  std::vector<double> moved = base;
  const double shift[18] = {0.6, 0, 0,    -0.2, 0, 0, 0, 0.1,   0,
                            0,   0, -0.1, 0.05, 0, 0, 0, -0.05, 0};
  for (std::size_t k = 0; k < moved.size(); ++k) {
    moved[k] += shift[k];
  }
  double minx = shift[0];
  double maxx = shift[0];
  double miny = shift[1];
  double maxy = shift[1];
  double minz = shift[2];
  double maxz = shift[2];
  for (std::size_t a = 1; a < moved.size() / 3; ++a) {
    minx = std::min(minx, shift[3 * a]);
    maxx = std::max(maxx, shift[3 * a]);
    miny = std::min(miny, shift[3 * a + 1]);
    maxy = std::max(maxy, shift[3 * a + 1]);
    minz = std::min(minz, shift[3 * a + 2]);
    maxz = std::max(maxz, shift[3 * a + 2]);
  }
  const double ex = maxx - minx;
  const double ey = maxy - miny;
  const double ez = maxz - minz;
  REQUIRE(ex * ex + ey * ey + ez * ez < 1.0);
  REQUIRE(std::abs(shift[0]) > 0.5);

  rgpot::ForceInput in_moved{.nAtoms = moved.size() / 3,
                             .pos = moved.data(),
                             .atmnrs = types.data(),
                             .box = box};
  pot.forceImpl(in_moved, &out);
  require_close(out.energy, forces,
                lj_oracle(moved, box, {{true, true, true}}, 6.0));
}

#ifdef RGPOT_HAS_FORTRAN_POTS
TEST_CASE("WaterH takes the nearest image however the lattice is written", "[fastnlist][water]") {
  // The reduced cell. Each written form adds whole lattice vectors to its
  // rows, so every form spans the same lattice.
  const double cell[9] = {12, 0, 0, 1, 12, 0, 0, 1, 12};
  const std::vector<double> pos = {1.3,  2.1, 1.9, 0.6, 1.0, 1.1, 7.9, 7.3,
                                   2.4,  7.1, 6.1, 1.9, 1.2, 1.3, 1.8, 7.8,
                                   6.9,  1.6, 6.0, 6.0, 7.0};
  const std::vector<int> z = {1, 1, 1, 1, 8, 8, 1};
  const int nat = static_cast<int>(z.size());
  const double *lone = pos.data() + 3 * (nat - 1);

  // The cluster of the shortest of 7^3 explicit images of each site.
  std::vector<double> open = pos;
  for (int site = 0; site < nat - 1; ++site) {
    double best = std::numeric_limits<double>::infinity();
    for (int i = -3; i <= 3; ++i) {
      for (int j = -3; j <= 3; ++j) {
        for (int k = -3; k <= 3; ++k) {
          double image[3];
          double r2 = 0.0;
          for (int x = 0; x < 3; ++x) {
            image[x] = pos[3 * site + x] + i * cell[x] + j * cell[3 + x] + k * cell[6 + x];
            r2 += (image[x] - lone[x]) * (image[x] - lone[x]);
          }
          if (r2 < best) {
            best = r2;
            std::copy_n(image, 3, open.begin() + 3 * site);
          }
        }
      }
    }
  }
  const double zero[9] = {};
  std::vector<double> want(pos.size(), 0.0);
  double want_energy = 0.0;
  REQUIRE(rgpot_water_h_force(nat, open.data(), z.data(), zero, want.data(), &want_energy) == 0);

  const int slant[][2] = {{0, 0}, {1, 1}, {3, 2}, {-3, 3}, {25, -17}, {1000, 0}, {1000, -1000}};
  for (const auto &[ba, cb] : slant) {
    CAPTURE(ba, cb);
    double written[9];
    for (int x = 0; x < 3; ++x) {
      written[x] = cell[x];
      written[3 + x] = cell[3 + x] + ba * cell[x];
      written[6 + x] = cell[6 + x] + cb * cell[3 + x];
    }
    std::vector<double> forces(pos.size(), 0.0);
    double energy = 0.0;
    REQUIRE(rgpot_water_h_force(nat, pos.data(), z.data(), written, forces.data(), &energy) == 0);
    CHECK_THAT(energy, WithinAbs(want_energy, 1e-11));
    CHECK_THAT(max_abs(forces, want), WithinAbs(0.0, 1e-10));
  }

  std::vector<double> broken = pos;
  broken[0] = std::numeric_limits<double>::quiet_NaN();
  std::vector<double> forces(pos.size(), 0.0);
  double energy = 0.0;
  CHECK(rgpot_water_h_force(nat, broken.data(), z.data(), cell, forces.data(), &energy) != 0);
}
#endif

TEST_CASE("Linkcell pairs match every image inside the cutoff",
          "[fastnlist][linkcell]") {
  const std::array<bool, 3> periodic{{true, true, true}};
  const std::vector<double> pos = {0.2, 0.3, 0.4, 1.5, 2.2, 0.8, 3.1, 0.5, 2.7};

  // A cube whose face is shorter than the cutoff, so one pair has more
  // than one image, including an atom with itself.
  const double cube[9] = {4, 0, 0, 0, 4, 0, 0, 0, 4};
  const double cube_cut = 6.0;
  REQUIRE(shortest_periodic_face(cube, periodic) < cube_cut);
  require_linkcell_pairs(pos, cube, periodic, cube_cut);

  // A skew cell, also with a face shorter than the cutoff. The image
  // vector uses the off-diagonal lattice entries.
  const double skew[9] = {5, 0, 0, 1.2, 3.5, 0, 0.4, 0.3, 6};
  const double skew_cut = 7.0;
  REQUIRE(skew[3] != 0.0);
  REQUIRE(shortest_periodic_face(skew, periodic) < skew_cut);
  require_linkcell_pairs(pos, skew, periodic, skew_cut);
}
