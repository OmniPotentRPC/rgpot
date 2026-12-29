#pragma once
// MIT License
// Copyright 2023--present rgpot developers
//
// The posterior mean of the trained states under data/gpr, written out from
// the formulas that GPRPot.hpp documents, with no code of gpridge.

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <string>
#include <utility>
#include <vector>

#include "gpr_rows.hpp"
#include "gpr_states.hpp"

namespace rgpot::testgpr {

class Posterior {
public:
  struct Point {
    double energy = 0.0;
    std::vector<double> gradient; ///< Over the atoms that move.
    double energy_error = 0.0;    ///< Bounds the effect of rounding.
    double gradient_error = 0.0;
  };

  /// @p jitter is the fraction that GPRConfig::jitter_variance is.
  Posterior(StoredState state, double jitter) : m_state(std::move(state)) {
    const auto arrays = stateOf(m_state.name);
    const auto one = [&](const char *name) {
      return arrays.at(name).f64().at(0);
    };
    m_signal = one("magn_sigma2");
    m_mean = one("output_mean");
    m_scale = one("output_scale");
    m_lengths = arrays.at("length_scale").f64();
    const auto R = arrays.at("R").f64(), E = arrays.at("E").f64(),
               G = arrays.at("G").f64();
    const std::size_t width = arrays.at("R").shape.at(1);
    for (std::size_t r = 0; r * width < R.size(); ++r) {
      const auto from = R.begin() + static_cast<std::ptrdiff_t>(r * width);
      const std::vector<double> x(from,
                                  from + static_cast<std::ptrdiff_t>(width));
      std::vector<double> slope;
      const double offset = prior(x, slope) + m_mean;
      m_weights.push_back((E[r] - offset) / m_scale);
      for (std::size_t k = 0; k < width; ++k) {
        m_weights.push_back((G[r * width + k] - slope[k]) / m_scale);
      }
      m_rows.push_back(inverseDistances(x));
    }

    Matrix a;
    for (const Inverse &row : m_rows) {
      for (auto &line : covariance(row)) {
        a.push_back(std::move(line));
      }
    }
    // The state holds its noise in units of the standardized targets.
    const double noise = one("sigma2") + jitter;
    double norm = 0.0;
    for (std::size_t i = 0; i < a.size(); ++i) {
      a[i][i] += noise;
      double sum = 0.0;
      for (const double value : a[i]) {
        sum += std::abs(value);
      }
      norm = std::max(norm, sum);
    }
    solve(a);
    // Rounding gives the exact weights of a matrix that is off by about the
    // unit roundoff u times its norm, so they are off by u |A| |A^-1| |w|.
    // No eigenvalue is below the noise, because covariances have none below
    // zero, and |A| is at most the largest sum of a row.
    double square = 0.0;
    for (const double weight : m_weights) {
      square += weight * weight;
    }
    m_error = 0.5 * std::numeric_limits<double>::epsilon() * norm / noise *
              std::sqrt(square);
  }

  /// The prediction at @p x, which holds the moving coordinates alone.
  [[nodiscard]] Point at(const std::vector<double> &x) const {
    Point out;
    out.energy = prior(x, out.gradient) + m_mean;
    const Matrix k = covariance(inverseDistances(x));
    for (std::size_t i = 0; i < k.size(); ++i) {
      double sum = 0.0, square = 0.0;
      for (std::size_t j = 0; j < m_weights.size(); ++j) {
        sum += k[i][j] * m_weights[j];
        square += k[i][j] * k[i][j];
      }
      const double error = m_scale * std::sqrt(square) * m_error;
      if (i == 0) {
        out.energy += m_scale * sum;
        out.energy_error = error;
      } else {
        out.gradient[i - 1] += m_scale * sum;
        out.gradient_error = std::max(out.gradient_error, error);
      }
    }
    return out;
  }

private:
  using Matrix = std::vector<std::vector<double>>;
  /// 1/r of every pair in the model, its gradient, and its length scale.
  struct Inverse {
    std::vector<double> q;
    Matrix dq;
    std::vector<double> length;
  };

  /// Calls @p each with the atoms i < j of every pair that has one which
  /// moves, their distance, and its gradient over the moving coordinates.
  template <class Each>
  void eachPair(const std::vector<double> &x, Each &&each) const {
    const auto &roles = m_state.roles;
    std::vector<double> places = kBase;
    std::vector<std::size_t> column(roles.size());
    std::size_t next = 0;
    for (std::size_t i = 0; i < roles.size(); ++i) {
      if (roles[i] == Role::Moving) {
        column[i] = next;
        std::copy_n(x.data() + next, 3, places.data() + 3 * i);
        next += 3;
      }
    }
    for (std::size_t i = 0; i < roles.size(); ++i) {
      for (std::size_t j = i + 1; j < roles.size(); ++j) {
        if (roles[i] == Role::Left || roles[j] == Role::Left ||
            (roles[i] == Role::Frozen && roles[j] == Role::Frozen)) {
          continue;
        }
        const double *a = places.data() + 3 * i, *b = places.data() + 3 * j;
        const double r = std::hypot(a[0] - b[0], a[1] - b[1], a[2] - b[2]);
        std::vector<double> gradient(x.size(), 0.0);
        for (std::size_t axis = 0; axis < 3; ++axis) {
          const double part = (a[axis] - b[axis]) / r;
          if (roles[i] == Role::Moving) {
            gradient[column[i] + axis] = part;
          }
          if (roles[j] == Role::Moving) {
            gradient[column[j] + axis] = -part;
          }
        }
        each(i, j, r, gradient);
      }
    }
  }

  [[nodiscard]] Inverse inverseDistances(const std::vector<double> &x) const {
    // The states number O, H and C from zero, and the pairs of types along
    // the upper triangle.
    const std::vector<std::size_t> types = {0, 1, 1, 2, 0};
    Inverse out;
    eachPair(x, [&](std::size_t i, std::size_t j, double r,
                    const std::vector<double> &dr) {
      const auto [a, b] = std::minmax(types[i], types[j]);
      out.length.push_back(m_lengths.at(a * (5 - a) / 2 + b));
      out.q.push_back(1.0 / r);
      out.dq.push_back(times(dr, -1.0 / (r * r)));
    });
    return out;
  }

  /// Covariances of the energy (row 0) and the gradient at @p x with the
  /// energy and the gradient of every training row.
  [[nodiscard]] Matrix covariance(const Inverse &x) const {
    const std::size_t width = 1 + x.dq.front().size();
    Matrix out(width, std::vector<double>(m_rows.size() * width));
    for (std::size_t r = 0; r < m_rows.size(); ++r) {
      const Inverse &y = m_rows[r];
      // k = s^2 exp(-sum (q - q')^2 / l^2), with its derivatives over x as
      // row and over y as column.
      double exponent = 0.0;
      std::vector<double> here(width, 0.0), there(width, 0.0);
      here[0] = there[0] = 1.0;
      Matrix mixed(width, std::vector<double>(width, 0.0));
      for (std::size_t p = 0; p < x.q.size(); ++p) {
        const double gap = x.q[p] - y.q[p];
        const double w = 1.0 / (x.length[p] * x.length[p]);
        exponent += w * gap * gap;
        for (std::size_t a = 1; a < width; ++a) {
          here[a] -= 2.0 * w * gap * x.dq[p][a - 1];
          there[a] += 2.0 * w * gap * y.dq[p][a - 1];
          for (std::size_t b = 1; b < width; ++b) {
            mixed[a][b] += 2.0 * w * x.dq[p][a - 1] * y.dq[p][b - 1];
          }
        }
      }
      const double k = m_signal * std::exp(-exponent);
      for (std::size_t a = 0; a < width; ++a) {
        for (std::size_t b = 0; b < width; ++b) {
          out[a][r * width + b] = k * (here[a] * there[b] + mixed[a][b]);
        }
      }
    }
    return out;
  }

  /// Solves for the weights through the Cholesky factor of @p a.
  void solve(Matrix &a) {
    auto &w = m_weights;
    for (std::size_t i = 0; i < a.size(); ++i) {
      for (std::size_t j = 0; j <= i; ++j) {
        double sum = a[i][j];
        for (std::size_t k = 0; k < j; ++k) {
          sum -= a[i][k] * a[j][k];
        }
        a[i][j] = i == j ? std::sqrt(sum) : sum / a[j][j];
      }
      for (std::size_t k = 0; k < i; ++k) {
        w[i] -= a[i][k] * w[k];
      }
      w[i] /= a[i][i];
    }
    for (std::size_t i = a.size(); i-- > 0;) {
      for (std::size_t k = i + 1; k < a.size(); ++k) {
        w[i] -= a[k][i] * w[k];
      }
      w[i] /= a[i][i];
    }
  }

  /// The prior mean at @p x: zero, or Morse pairs of 4 eV and 2/Angstrom at
  /// the sum of the covalent radii, switched off from 1.2 to 1.5 of it.
  double prior(const std::vector<double> &x,
               std::vector<double> &gradient) const {
    gradient.assign(x.size(), 0.0);
    double energy = 0.0;
    if (!m_state.morse) {
      return energy;
    }
    const auto radius = [](int number) {
      return number == 1 ? 0.31 : number == 6 ? 0.76 : 0.66;
    };
    eachPair(x, [&](std::size_t i, std::size_t j, double r,
                    const std::vector<double> &dr) {
      const double bond = radius(kNumbers[i]) + radius(kNumbers[j]);
      const double decayed = std::exp(-2.0 * (r - bond));
      const double well = 4.0 * (1.0 - decayed) * (1.0 - decayed);
      const double t = std::clamp((r / bond - 1.2) / 0.3, 0.0, 1.0);
      const double u = 1.0 - t;
      const double on = u * u * u * (1.0 + 3.0 * t + 6.0 * t * t);
      energy += on * well;
      const double slope = on * 16.0 * (1.0 - decayed) * decayed -
                           30.0 * t * t * u * u / (0.3 * bond) * well;
      for (std::size_t k = 0; k < x.size(); ++k) {
        gradient[k] += slope * dr[k];
      }
    });
    return energy;
  }

  StoredState m_state;
  std::vector<double> m_lengths;
  double m_signal = 0.0;
  double m_mean = 0.0;
  double m_scale = 0.0;
  std::vector<Inverse> m_rows;
  std::vector<double> m_weights;
  double m_error = 0.0;
};

} // namespace rgpot::testgpr
