# /// script
# requires-python = ">=3.10"
# dependencies = ["jax>=0.4.30", "numpy>=1.26"]
# ///
# MIT License
# Copyright 2023--present rgpot developers
"""References for periodic cells that are short compared with the cutoff.

In such a cell an atom sees several images of one partner, and images of
itself. This script lists every lattice vector that can reach, evaluates the
published form of each potential on that list, and takes forces and strain
derivatives by automatic differentiation. It shares no code with the kernels.

Every potential has one file in CppCore/tests/data/image_sums/, which
CppCore/tests/ImageSums.hpp reads. Units are eV and Angstrom. The line
`cutoff C` holds for all frames of a file. A frame holds

  frame NAME          name of the cell
  cell                three cell vectors, one after the other
  terms N             number of terms in the energy sum
  magnitude A         sum of their absolute values
  energy E
  stress              (1/V) dE/d(strain), row by row; water has none
  atom Z x y z fx fy fz

N and A bound the rounding error of the sum, so the tests derive their
tolerance from them.

The frame `cluster` is the opposite case: a piece of crystal in a cube of 20
Angstrom, where one image of each pair is in reach.

Run: uv run scripts/validation/image_sums.py [NAME ...]
"""

import sys
from pathlib import Path

import jax
import jax.numpy as jnp
import numpy as np

jax.config.update("jax_enable_x64", True)

OUT = Path(__file__).resolve().parents[2] / "CppCore/tests/data/image_sums"


# ---- Neighbours ------------------------------------------------------------
def heights(cell):
    """Distance between opposite faces, one per cell vector."""
    volume = abs(np.linalg.det(cell))
    return np.array(
        [
            volume / np.linalg.norm(np.cross(cell[(k + 1) % 3], cell[(k + 2) % 3]))
            for k in range(3)
        ]
    )


def neighbours(pos, cell, cutoff, partners=None):
    """All directed (i, j, S) with 0 < |p_j + S cell - r_i| < cutoff.

    The partners p are the atoms r themselves, unless they are given."""
    partners = pos if partners is None else partners
    frac = np.vstack([pos, partners]) @ np.linalg.inv(cell)
    reach = np.ceil(cutoff / heights(cell)) + np.ceil(np.ptp(frac, axis=0)) + 1
    axes = [np.arange(-n, n + 1) for n in reach.astype(int)]
    grid = np.array(np.meshgrid(*axes, indexing="ij")).reshape(3, -1).T
    first, second, shift = [], [], []
    for i in range(len(pos)):
        for j in range(len(partners)):
            r = np.linalg.norm(partners[j] + grid @ cell - pos[i], axis=1)
            keep = grid[(r > 1e-10) & (r < cutoff)]
            first += [i] * len(keep)
            second += [j] * len(keep)
            shift += list(keep)
    return (
        np.array(first, int),
        np.array(second, int),
        np.array(shift, float).reshape(-1, 3),
    )


def triplets(first):
    """Unordered pairs of list entries that share their first atom."""
    p, q = [], []
    for centre in np.unique(first):
        rows = np.nonzero(first == centre)[0]
        a, b = np.triu_indices(len(rows), 1)
        p.append(rows[a])
        q.append(rows[b])
    return np.concatenate(p), np.concatenate(q)


def cosine(d, r, p, q):
    return (d[p] * d[q]).sum(1) / (r[p] * r[q])


def clear_of(pos, cell, cutoff):
    """Whether no pair is within 0.001 of the cutoff."""
    i, j, shift = neighbours(pos, cell, cutoff + 0.001)
    r = np.linalg.norm(pos[j] + shift @ cell - pos[i], axis=1)
    return r.max() < cutoff - 0.001


def switch(r, cutoff, width):
    """One up to `cutoff - width`, zero from `cutoff` on, smooth between."""
    x = jnp.clip((r - cutoff + width) / width, 0.0, 1.0)
    return (2.0 * x - 3.0) * x**2 + 1.0


def pairwise(terms):
    """The rule of a potential whose terms are functions of its bonds."""

    def rule(pos, cell, numbers, cutoff):
        i, j, shift = neighbours(pos, cell, cutoff)

        def parts(x, strain):
            d = (x[j] + shift @ cell - x[i]) @ (jnp.eye(3) + strain)
            return terms(i, j, d, jnp.sqrt((d * d).sum(1)), numbers)

        return parts

    return rule


def evaluate(model, pos, cell, numbers):
    """Term count, sum of magnitudes, energy, forces and stress."""
    rule, cutoff = model
    parts = rule(pos, cell, numbers, cutoff)

    def total(x, strain):
        return sum(part.sum() for part in parts(x, strain))

    x, zero = jnp.asarray(pos), jnp.zeros((3, 3))
    energy, (slope, strain) = jax.value_and_grad(total, argnums=(0, 1))(x, zero)
    listed = parts(x, zero)
    return (
        sum(part.size for part in listed),
        float(sum(abs(part).sum() for part in listed)),
        float(energy),
        -np.asarray(slope),
        np.asarray(strain) / abs(np.linalg.det(cell)),
    )


# ---- Silicon and carbon ----------------------------------------------------
def stillinger_weber(epsilon):
    """Stillinger and Weber, doi:10.1103/PhysRevB.31.5262."""
    sigma, a, lam, gamma = 2.0951, 1.8, 21.0, 1.2
    big_a, big_b = 7.049556277, 0.6022245584

    @pairwise
    def terms(i, j, d, r, numbers):
        rho = r / sigma
        cut = jnp.exp(1.0 / (rho - a))
        leg = jnp.exp(gamma / (rho - a))
        p, q = triplets(i)
        angle = (cosine(d, r, p, q) + 1.0 / 3.0) ** 2
        return [
            0.5 * epsilon * big_a * big_b * rho**-4 * cut,
            -0.5 * epsilon * big_a * cut,
            epsilon * lam * leg[p] * leg[q] * angle,
        ]

    return terms, a * sigma


def stillinger_weber_table():
    """That form with one row of parameters for each centre and pair of
    partners, which `sw_table.sw` lists in the columns of a LAMMPS sw file."""
    symbol = {6: "C", 14: "Si"}
    rows = {}
    for line in (OUT / "sw_table.sw").read_text().splitlines():
        if line and not line.startswith("#"):
            words = line.split()
            rows[tuple(words[:3])] = [float(word) for word in words[3:]]

    def columns(*atoms):
        return np.array([rows[tuple(symbol[z] for z in row)] for row in zip(*atoms)]).T

    @pairwise
    def terms(i, j, d, r, numbers):
        epsilon, sigma, a, _, gamma, _, big_a, big_b, high, low, _ = columns(
            numbers[i], numbers[j], numbers[j]
        )
        # A pair ends at its own a sigma, before the list does.
        inside = r < a * sigma
        rho = jnp.where(inside, r / sigma, 0.5 * a)
        cut = jnp.where(inside, jnp.exp(1.0 / (rho - a)), 0.0)
        leg = jnp.where(inside, jnp.exp(gamma / (rho - a)), 0.0)
        p, q = triplets(i)
        angular = columns(numbers[i[p]], numbers[j[p]], numbers[j[q]])
        angle = (cosine(d, r, p, q) - angular[5]) ** 2
        return [
            0.5 * epsilon * big_a * big_b * rho**-high * cut,
            -0.5 * epsilon * big_a * rho**-low * cut,
            angular[0] * angular[3] * leg[p] * leg[q] * angle,
        ]

    return terms, max(row[1] * row[2] for row in rows.values())


def tersoff():
    """Tersoff, doi:10.1103/PhysRevB.39.5566, Table I."""
    table = {
        6: (1.3936e3, 3.4674e2, 3.4879, 2.2119, 1.5724e-7, 7.2751e-1, 3.8049e4, 4.3484, -5.7058e-1, 1.8, 2.1),
        14: (1.8308e3, 4.7118e2, 2.4799, 1.7322, 1.1e-6, 7.8734e-1, 1.0039e5, 1.6217e1, -5.9825e-1, 2.7, 3.0),
    }
    unlike = 0.9776

    @pairwise
    def terms(i, j, d, r, numbers):
        species = np.array([table[int(z)] for z in numbers]).T
        big_a, big_b, inner, outer = (np.sqrt(x[i] * x[j]) for x in species[[0, 1, 9, 10]])
        lam, mu = (0.5 * (x[i] + x[j]) for x in species[2:4])
        chi = np.where(numbers[i] == numbers[j], 1.0, unlike)
        beta, n, c, width, h = species[4:9]
        ramp = jnp.clip((r - inner) / (outer - inner), 0.0, 1.0)
        taper = 0.5 + 0.5 * jnp.cos(jnp.pi * ramp)
        p, q = (np.concatenate(pair) for pair in (triplets(i), triplets(i)[::-1]))
        c2, d2, h = c[i[p]] ** 2, width[i[p]] ** 2, h[i[p]]
        g = 1 + c2 / d2 - c2 / (d2 + (h - cosine(d, r, p, q)) ** 2)
        zeta = jnp.zeros(len(i)).at[p].add(taper[q] * g)
        order = (1 + (beta[i] * zeta) ** n[i]) ** (-0.5 / n[i])
        return [
            0.5 * taper * big_a * jnp.exp(-lam * r),
            -0.5 * taper * chi * order * big_b * jnp.exp(-mu * r),
        ]

    return terms, max(row[-1] for row in table.values())


def edip():
    """Justo and others, doi:10.1103/PhysRevB.58.2539."""
    big_a, big_b, rho, a, sigma = 5.6714030, 2.0002804, 1.2085196, 3.1213820, 0.5774108
    lam, gamma, b, c = 1.4533108, 1.1247945, 3.1213820, 2.5609104
    delta, mu, big_q, order, beta = 78.7590539, 0.6966326, 312.1341346, 1.4074424, 0.0070975
    alpha, u1, u2, u3, u4 = 3.1083847, -0.165799, 32.557, 0.286198, 0.66

    @pairwise
    def terms(i, j, d, r, numbers):
        x = jnp.where(r > c, (r - c) / (b - c), 0.5)
        step = jnp.where(r > c, jnp.exp(alpha / (1.0 - x**-3)), 1.0)
        z = jnp.zeros(len(numbers)).at[i].add(step)
        cut = jnp.exp(sigma / (r - a))
        leg = jnp.exp(gamma / (r - a))
        p, q = triplets(i)
        zc = z[i[p]]
        tau = u1 + u2 * (u3 * jnp.exp(-u4 * zc) - jnp.exp(-2 * u4 * zc))
        w = big_q * jnp.exp(-mu * zc) * (cosine(d, r, p, q) + tau) ** 2
        return [
            big_a * (big_b / r) ** rho * cut,
            -big_a * order * jnp.exp(-beta * z[i] ** 2) * cut,
            leg[p] * leg[q] * lam * (1 - jnp.exp(-w) + delta / big_q * w),
        ]

    return terms, a


def spline(lo, hi, value, second):
    """Cubic spline on even knots, continued by straight lines."""
    value, second = jnp.asarray(value), jnp.asarray(second)
    step = (hi - lo) / (len(value) - 1)
    first = (value[1] - value[0]) / step - (2 * second[0] + second[1]) * step / 6
    last = (value[-1] - value[-2]) / step + (2 * second[-1] + second[-2]) * step / 6

    def at(x):
        k = jnp.clip(jnp.floor((x - lo) / step).astype(int), 0, len(value) - 2)
        b = (x - lo) / step - k
        a = 1 - b
        bend = (a**3 - a) * second[k] + (b**3 - b) * second[k + 1]
        inside = a * value[k] + b * value[k + 1] + bend * step**2 / 6
        below = value[0] + (x - lo) * first
        above = value[-1] + (x - hi) * last
        return jnp.where(x < lo, below, jnp.where(x > hi, above, inside))

    return at


def lenosky():
    """Lenosky and others, doi:10.1088/0965-0393/8/6/305."""
    phi = spline(
        1.5,
        4.5,
        [6.92994, -0.43995, -1.70123, -1.62473, -0.99696, -0.27391, -0.02499, -0.01784, -0.00961, 0.0],
        [
            165.33229480429, 39.415410391417, 6.8710036300407, 5.3406950884203, 1.5347960162782,
            -6.3347591535331, -1.7987794021458, 0.47429676211617, -0.040087646318907, -0.23942617684055,
        ],
    )
    rho = spline(
        1.5,
        3.5,
        [0.13747, -0.14831, -0.55972, -0.7311, -0.76283, -0.72918, -0.6662, -0.57328, -0.4069, -0.16662, 0.0],
        [
            -3.2275496741918, -6.4119006516165, 10.030652280658, 2.2937915289857, 1.7416816033995,
            0.54648205741626, 0.47189016693543, 2.056957274842, 2.3192807336964, -0.24908020962757,
            -12.371959895186,
        ],
    )
    leg = spline(
        1.5,
        3.5,
        [1.25031, 0.86821, 0.60846, 0.48756, 0.44163, 0.3761, 0.27145, 0.14814, 0.04855, 0.0],
        [
            27.904652711432, -4.5230754228635, 5.0531739800222, 1.1806545027747, -0.66693699112098,
            -0.89430653829079, -0.50891685571587, 0.66278396115427, 0.73976101109878, 2.5795319944506,
        ],
    )
    embed = spline(
        -1.77093,
        7.90852,
        [-1.07493, -0.20045, 0.41422, 0.87939, 1.26689, 1.62998, 1.97738, 2.39618],
        [
            -0.14827125747284, -0.14922155328475, -0.070113224223509, -0.03944902034923,
            -0.015815242579643, 0.026112640061855, -0.13786974745095, 0.74941595372657,
        ],
    )
    angle = spline(
        -1.0,
        0.80014,
        [5.25416, 2.35915, 1.19595, 1.22995, 2.03565, 3.42474, 4.94859, 5.61799],
        [
            15.826876132396, 31.176239377907, 16.589446539683, 11.08389250052, 9.088721638386,
            5.4902279653967, -18.823313223755, -7.7183416481005,
        ],
    )

    @pairwise
    def terms(i, j, d, r, numbers):
        p, q = triplets(i)
        density = jnp.zeros(len(numbers)).at[i].add(rho(r))
        density = density.at[i[p]].add(leg(r[p]) * leg(r[q]) * angle(cosine(d, r, p, q)))
        return [0.5 * phi(r), embed(density)]

    return terms, 4.5


# ---- Metals ----------------------------------------------------------------
def polynomial(density, coefficients):
    """The terms c_k density^k, k = 1, 2, ..., one array each."""
    return [c * density ** (k + 1) for k, c in enumerate(coefficients)]


def eam_al():
    """Embedded-atom aluminium of rgpot_eam_al.f90.

    Its parameters are rounded to single precision in the source, so they
    are rounded here as well.
    """

    def single(*values):
        return [float(np.float32(value)) for value in values]

    slope, big_a, a, big_b, b = single(
        -0.60647886749203, 2294.3609145535, 3.0205380362464, -192.06894637533, 1.5102690181232
    )
    scale, beta_a, beta_b, listed = single(
        0.87928364657088, 3.3068828537934, 6.6137657075868, 7.1
    )
    embed = single(
        4.4572157051836, 193.21775368064, -1173.6502684704, 4203.3500116196,
        -8785.1680280827, 10632.994102532, -6921.0410455328, 1875.2698365752,
    )

    def shape(r):
        return r**6 * (jnp.exp(-beta_a * r) + 512.0 * jnp.exp(-beta_b * r))

    def pair(r):
        return big_a * jnp.exp(-a * r) + big_b * jnp.exp(-b * r)

    @pairwise
    def terms(i, j, d, r, numbers):
        rho = scale * (shape(r) - shape(listed))
        density = jnp.zeros(len(numbers)).at[i].add(rho)
        return [
            0.5 * (pair(r) - pair(listed)),
            -slope * rho,
            slope * density,
            *polynomial(density, embed),
        ]

    # The kernel leaves out pairs beyond sqrt(0.9999) of the listed cutoff.
    return terms, np.sqrt(0.9999) * listed


def sutton_chen(cutoff):
    """Sutton and Chen, doi:10.1080/09500839008206493, for gold."""
    epsilon, a, c, n, m = 1.27930e-2, 4.08, 34.408, 10, 8

    @pairwise
    def terms(i, j, d, r, numbers):
        density = jnp.zeros(len(numbers)).at[i].add((a / r) ** m)
        return [0.5 * epsilon * (a / r) ** n, -epsilon * c * jnp.sqrt(density)]

    return terms, cutoff


def voter_chen():
    """Voter and Chen, doi:10.1557/PROC-82-175, with the table of
    EAM/Parameters.h.

    A cell holds one element. Its pair term and density end with a jump at
    the cutoff of that element.
    """
    table = {
        13: (3.63262, 1.49303, 2.12396, 3.45762, 3.54208, 5.555,
             [-0.0847305, 17.0887, 60.7909, -75.8412, 39.9948, -6.21563, -3.07993, 1.51365, -0.196034]),
        46: (1.6054, 1.55083, 2.35604, 3.35148, 3.34715, 5.4120,
             [0.0992627, 4.8356, -0.368647, 17.2739, -18.450, 9.5018, -2.69876, 0.405341, -0.0251768]),
        79: (0.669134, 1.89707, 2.57021, 3.69785, 3.69674, 5.5155,
             [-0.198791, -27.7663, 224.068, -594.101, 1316.31, -2070.62, 1973.14, -1012.02, 214.373]),
    }

    @pairwise
    def terms(i, j, d, r, numbers):
        depth, alpha, bond, beta_a, beta_b, cutoff, embed = table[int(numbers[0])]
        inside = r < cutoff
        pair = depth * ((1.0 - jnp.exp(-alpha * (r - bond))) ** 2 - 1.0)
        rho = r**6 * (jnp.exp(-beta_a * r) + 512.0 * jnp.exp(-2.0 * beta_b * r))
        density = jnp.zeros(len(numbers)).at[i].add(jnp.where(inside, rho, 0.0))
        return [
            0.5 * jnp.where(inside, pair, 0.0),
            jnp.full(len(numbers), embed[0]),
            *polynomial(density, embed[1:]),
        ]

    return terms, max(row[5] for row in table.values())


def cuh2():
    """Copper and hydrogen, the parameters of rgpot_cuh2.f90."""
    cutoff = 6.1
    copper = (-112.945, 8510.04, -261734.0, 4780090.0, -52341900.0, 339124000.0, -1201500000.0, 1796190000.0)
    hydrogen = (-81.7537, 838.668, -3952.35, 8767.87, -6599.37)

    def two(big_a, a, big_b, b):
        def value(r):
            return big_a * jnp.exp(-a * r) + big_b * jnp.exp(-b * r)

        return lambda r: value(r) - value(cutoff)

    cu_cu = two(2862.3, 3.51236, -109.107, 1.75618)
    h_h = two(79.5013, 2.47961, -107.555, 2.99918)
    h_cu = two(86.1495, 4.21154, 15355.5, 6.07604)
    from_h = two(2.14389, 3.77701, 0.0, 0.0)

    def shape(r):
        return 0.273072 * r**6 * (jnp.exp(-3.69051 * r) + 512.0 * jnp.exp(-7.38101 * r))

    @pairwise
    def terms(i, j, d, r, numbers):
        cu = numbers == 29
        phi = jnp.where(cu[i] & cu[j], cu_cu(r), jnp.where(cu[i] | cu[j], h_cu(r), h_h(r)))
        rho = jnp.where(cu[j], shape(r) - shape(cutoff), from_h(r))
        density = jnp.zeros(len(numbers)).at[i].add(rho)
        return [
            0.5 * phi,
            *(jnp.where(cu, part, 0.0) for part in polynomial(density, copper)),
            *(jnp.where(cu, 0.0, part) for part in polynomial(density, hydrogen)),
        ]

    return terms, cutoff


def fehe():
    """Iron and helium, the parameters of rgpot_fehe.f90.

    The iron part is doi:10.1088/0953-8984/16/27/003.
    """
    screen = ((0.18180, 28.616724320005), (0.50990, 8.4267310396064),
              (0.28020, 3.6030244464156), (0.02817, 1.8028536321603))
    fe_fe = ((2.2, -27.444805994228), (2.3, 15.738054058489), (2.4, 2.2077118733936),
             (2.5, -2.4989799053251), (2.6, 4.2099676494795), (2.7, -0.77361294129713),
             (2.8, 0.80656414937789), (3.0, -2.3194358924605), (3.3, 2.6577406128280),
             (3.7, -1.0260416933564), (4.2, 0.35018615891957), (4.7, -0.058531821042271),
             (5.3, -0.0030458824556234))
    fe_rho = ((2.4, 11.686859407970), (3.2, -0.014710740098830), (4.2, 0.47193527075943))
    fe_he = ((1.5440, 559.804426025391), (1.6155, -45.916354995728), (1.6896, 35.550312671661),
             (1.8017, 164.319865173340), (2.0482, -1.727464405060), (2.3816, 0.106771826237),
             (3.5067, 0.073715269849), (3.9028, 0.038235287677))
    decay = 1.5312426703208 / 0.529177210818181818
    well = 10.956 * 1.380658e-23 / 1.602177e-19

    def knots(r, table):
        return sum(c * jnp.maximum(knot - r, 0.0) ** 3 for knot, c in table)

    def iron(r):
        core = 9734.2365892908 / r * sum(w * jnp.exp(-k * r) for w, k in screen)
        bridge = jnp.exp(7.4122709384068 - 0.64180690713367 * r - 2.6043547961722 * r**2 + 0.62625393931230 * r**3)
        return jnp.where(r < 1.0, core, jnp.where(r < 2.05, bridge, knots(r, fe_fe)))

    def helium(r):
        x = r / 2.9683
        damp = jnp.where(x < 1.438, jnp.exp(-((1.438 / x - 1) ** 2)), 1.0)
        tail = 1.35186623 / x**6 + 0.41495143 / x**8 + 0.17151143 / x**10
        return well * (186924.404 * jnp.exp(-10.5717543 * x - 2.07758779 * x**2) - damp * tail)

    def root(x):
        return jnp.where(x > 0, jnp.sqrt(jnp.where(x > 0, x, 1.0)), 0.0)

    @pairwise
    def terms(i, j, d, r, numbers):
        fe = numbers == 26
        both, mixed = fe[i] & fe[j], fe[i] != fe[j]
        phi = jnp.where(both, iron(r), jnp.where(mixed, knots(r, fe_he), helium(r)))
        band_d = jnp.where(both, knots(r, fe_rho), 0.0)
        band_s = jnp.where(mixed & (r <= 4.10), 20.0 * r**3 * jnp.exp(-2 * decay * r), 0.0)
        rho_d = jnp.zeros(len(numbers)).at[i].add(band_d)
        rho_s = jnp.zeros(len(numbers)).at[i].add(band_s)
        return [
            0.5 * phi,
            jnp.where(fe, -root(rho_d), 0.0),
            jnp.where(fe, -6.7314115586063e-4 * rho_d**2, 0.0),
            jnp.where(fe, 7.6514905604792e-8 * rho_d**4, 0.0),
            0.220813420485 * root(rho_s),
            1.367508764130 * rho_s**2,
            3.382256025271 * rho_s**4,
        ]

    return terms, 5.4


def platinum():
    """The Lennard-Jones platinum of PotentialBase::computePt."""
    epsilon, sigma, cutoff, width = 0.68165797577788501, 2.54, 6.5, 2.0

    @pairwise
    def terms(i, j, d, r, numbers):
        scale = 2.0 * epsilon * switch(r, cutoff, width)
        return [scale * (sigma / r) ** 12, -scale * (sigma / r) ** 6]

    return terms, cutoff


# ---- Water -----------------------------------------------------------------
# Bond terms of Carney, Curtiss and Langhoff,
# doi:10.1016/0022-2852(76)90328-3, Table II, in 1e-12 erg/Angstrom^2. The
# kernels use the elementary charge of CODATA 2002.
BOND_TERMS = np.array(
    [84.54, -1.01, 2.288, 7.607, -10.168, 0.201, 4.308, -4.020, -1.175, -1.595,
     -10.684, -6.162, 2.717, 6.328, -4.020, -4.70, 3.05, -0.0318]
) * 1e-12 * 1e-7 / 1.60217653e-19  # fmt: skip
BOND_LENGTH = 0.9572
COULOMB = 14.399644532010862  # e^2 / (4 pi eps0) in eV Angstrom


def bond_terms(arm, length, angle):
    """Terms inside each molecule, from its two vectors O-H."""
    r = jnp.sqrt((arm**2).sum(2))
    p, q = ((r - length) / (r - length + BOND_LENGTH)).T
    t = jnp.arccos((arm[:, 0] * arm[:, 1]).sum(1) / (r[:, 0] * r[:, 1])) - angle
    shapes = [
        (p**2 + q**2) / 2, p * q, (p + q) * t, t**2 / 2,
        p**3 + q**3, (p + q) * p * q, (p**2 + q**2) * t, p * q * t, (p + q) * t**2, t**3,
        p**4 + q**4, p * q * (p**2 + q**2), p**2 * q**2, (p**3 + q**3) * t,
        (p + q) * p * q * t, (p**2 + q**2) * t**2, p * q * t**2, t**4,
    ]  # fmt: skip
    return [BOND_LENGTH**2 * c * shape for c, shape in zip(BOND_TERMS, shapes)]


def water(square, sigma, epsilon, length, angle, bisector=0.0, constant=0.0, metal=False):
    """Water with charges +1, +1 and -2 times sqrt(square), in the order all
    hydrogens in pairs, all oxygens, all platinum. Each molecule is whole.

    The negative charge sits `bisector` times the sum of the vectors O-H away
    from the oxygen. A molecule interacts as a whole: the distance of the
    centres of charge switches its nine Coulomb terms. With `metal` the plane
    z = 0 is a mirror of the charges, and platinum acts on each atom.
    """
    cutoff, width = 8.5, 1.0
    signs = np.array([1.0, 1.0, -2.0])

    def rule(pos, cell, numbers, reach):
        n = int((numbers == 8).sum())
        owner = np.repeat(np.arange(n), 2)
        oxygen = pos[2 * n : 3 * n]
        i, j, shift = neighbours(oxygen, cell, reach)
        mirror = np.array([1.0, 1.0, -1.0])
        a, b, lift = neighbours(oxygen, cell, reach, oxygen * mirror)
        h, m, step = neighbours(pos[: 3 * n], cell, cutoff, pos[3 * n :])

        def charged(sites, partners, scale):
            """The nine Coulomb terms of each pair of molecules."""
            centre = jnp.sqrt(((sites - partners).mean(1) ** 2).sum(1))
            d = sites[:, :, None] - partners[:, None]
            r = jnp.sqrt((d**2).sum(3))
            scale = scale * COULOMB * square * switch(centre, cutoff, width)
            return scale[:, None, None] * np.outer(signs, signs) / r

        def parts(x, strain):
            o = x[2 * n : 3 * n]
            arm = (x[: 2 * n] - o[owner]).reshape(n, 2, 3)
            sites = o[:, None] + jnp.stack(
                [arm[:, 0], arm[:, 1], bisector * arm.sum(1)], axis=1
            )
            r = jnp.sqrt(((o[j] + shift @ cell - o[i]) ** 2).sum(1))
            scale = 2.0 * epsilon * switch(r, cutoff, width)
            listed = [
                *bond_terms(arm, length, angle),
                jnp.full(n, constant),
                scale * (sigma / r) ** 12,
                -scale * (sigma / r) ** 6,
                charged(sites[i], sites[j] + (shift @ cell)[:, None], 0.5),
            ]
            if not metal:
                return listed
            images = sites[b] * mirror + (lift @ cell)[:, None]
            d = x[3 * n + m] + step @ cell - x[h]
            return [*listed, charged(sites[a], images, -0.5), *on_platinum(d, h < 2 * n)]

        return parts

    def on_platinum(d, hydrogen):
        """Zhu and Philpott, doi:10.1063/1.467012."""
        depth, size, tenth = (
            np.where(hydrogen, *pair)
            for pair in (
                (0.016217645873043762, 0.03387330127291549),
                (2.730249677569295, 2.7735458150747108),
                (1.2, 1.28),
            )
        )
        flat, high, alpha = (d[:, :2] ** 2).sum(1), d[:, 2] ** 2, 0.8
        r = jnp.sqrt(flat + high)
        scale = 4.0 * depth * switch(r, cutoff, width)
        return [
            scale * (size**2 / (alpha**2 * flat + high)) ** 6,
            -scale * (size**2 / (flat / alpha**2 + high)) ** 3,
            -scale * tenth * (size / r) ** 10,
        ]

    # No two atoms of molecules within the cutoff are farther apart.
    return rule, cutoff + 2.0


def tip4p():
    """Jorgensen and others, doi:10.1063/1.445869."""
    length, angle = BOND_LENGTH, np.deg2rad(104.52)
    epsilon = 78.0 * 1.3806505e-23 / 1.60217653e-19
    bisector = 0.150 / (2.0 * length * np.cos(angle / 2.0))
    return water(0.520**2, 3.154, epsilon, length, angle, bisector)


def spce(**kinds):
    """Berendsen, Grigera and Straatsma, doi:10.1021/j100308a038, with the
    rounded parameters of the kernel."""
    return water(0.179606, 3.16556, 0.00673853, 1.0, 1.91063, **kinds)


# ---- Cells -----------------------------------------------------------------
DIAMOND = [[0, 0, 0], [0, 0.5, 0.5], [0.5, 0, 0.5], [0.5, 0.5, 0],
           [0.25, 0.25, 0.25], [0.25, 0.75, 0.75], [0.75, 0.25, 0.75], [0.75, 0.75, 0.25]]
FCC = DIAMOND[:4]
BCC = [[0, 0, 0], [0.5, 0.5, 0.5]]
CUBIC = np.eye(3)
SHEARED = np.array([[1, 0, 0], [0.31, 1, 0], [-0.22, 0.17, 1]])
FCC_PRIMITIVE = np.array([[0, 0.5, 0.5], [0.5, 0, 0.5], [0.5, 0.5, 0]])
BCC_PRIMITIVE = np.array([[-0.5, 0.5, 0.5], [0.5, -0.5, 0.5], [0.5, 0.5, -0.5]])


def shaken(pos):
    """Moves each coordinate by up to 0.06, so no force is zero by symmetry."""
    k = np.arange(pos.size).reshape(pos.shape)
    return pos + 0.06 * np.sin(1.3 * k + 0.7) * np.cos(0.6 * k)


def crystal(name, numbers, basis, cell, extra=()):
    """`extra` holds Cartesian positions of further atoms."""
    pos = shaken(np.array(basis, float) @ cell)
    return name, np.array(numbers), np.vstack([pos, *extra]), np.array(cell, float)


def cluster(number, basis, edge, repeat=1):
    """`repeat` cubic cells along each axis, in the middle of a wide cube. The
    atoms stay on their sites, with the five decimals of a coordinate file."""
    cells = np.array(list(np.ndindex(repeat, repeat, repeat)))
    sites = (cells[:, None] + np.array(basis)).reshape(-1, 3)
    pos = np.round(10.0 + edge * (sites - repeat / 2), 5)
    return "cluster", np.full(len(pos), number), pos, 20.0 * CUBIC


def molecules(name, cell, oxygens, bonds, metal=()):
    """Water with its oxygens at the given places and a hydrogen along each of
    two directions, on platinum at the places `metal`."""
    cell, oxygens, bonds = (np.array(part, float) for part in (cell, oxygens, bonds))
    bonds *= 0.98 / np.linalg.norm(bonds, axis=2, keepdims=True)
    hydrogens = (oxygens[:, None] + bonds).reshape(-1, 3)
    pos = shaken(np.vstack([hydrogens, oxygens, *metal]))
    n = len(oxygens)
    return name, np.array([1] * 2 * n + [8] * n + [78] * len(metal)), pos, cell


def silicon():
    return [
        crystal("cubic", [14] * 8, DIAMOND, 5.431 * CUBIC),
        crystal("sheared", [14] * 8, DIAMOND, 5.431 * SHEARED),
        crystal("primitive", [14] * 2, DIAMOND[0::4], 5.431 * FCC_PRIMITIVE),
        crystal("dense", [14] * 2, BCC, 2.95 * SHEARED),
        crystal("one_atom", [14], [[0, 0, 0]], 2.60 * CUBIC),
        cluster(14, DIAMOND, 5.43),
    ]


def silicon_carbide():
    return [
        crystal("cubic", [14] * 4 + [6] * 4, DIAMOND, 4.36 * CUBIC),
        crystal("sheared", [14] * 4 + [6] * 4, DIAMOND, 4.36 * SHEARED),
        crystal("primitive", [14, 6], DIAMOND[0::4], 4.36 * FCC_PRIMITIVE),
        crystal("diamond", [6] * 2, DIAMOND[0::4], 3.57 * FCC_PRIMITIVE),
        crystal("dense", [14, 6], BCC, 2.5 * SHEARED),
        crystal("one_atom", [6], [[0, 0, 0]], 1.95 * CUBIC),
    ]


def aluminium():
    return [
        crystal("cubic", [13] * 4, FCC, 4.05 * CUBIC),
        crystal("sheared", [13] * 4, FCC, 4.05 * SHEARED),
        crystal("one_atom", [13], [[0, 0, 0]], 4.05 * FCC_PRIMITIVE),
        cluster(13, FCC, 4.05),
    ]


def gold():
    return [
        crystal("cubic", [79] * 4, FCC, 4.08 * CUBIC),
        crystal("sheared", [79] * 4, FCC, 4.08 * SHEARED),
        crystal("one_atom", [79], [[0, 0, 0]], 4.08 * FCC_PRIMITIVE),
    ]


def voter_metals():
    return [
        *aluminium(),
        crystal("palladium", [46] * 4, FCC, 3.89 * SHEARED),
        crystal("gold", [79], [[0, 0, 0]], 4.08 * FCC_PRIMITIVE),
    ]


def copper_hydrogen():
    return [
        crystal("cubic", [29] * 4 + [1], FCC, 3.615 * CUBIC, [[1.8, 0.1, 0.05]]),
        crystal("sheared", [29] * 4, FCC, 3.615 * SHEARED),
        crystal("one_atom", [29], [[0, 0, 0]], 3.615 * FCC_PRIMITIVE),
    ]


def iron_helium():
    return [
        crystal("cubic", [26] * 2, BCC, 2.87 * CUBIC),
        crystal("sheared", [26] * 2 + [2], BCC, 3.3 * SHEARED, [[1.65, 0.1, 0.2]]),
        crystal("one_atom", [26], [[0, 0, 0]], 2.87 * BCC_PRIMITIVE),
        crystal("helium", [2], [[0, 0, 0]], 2.90 * CUBIC),
        cluster(26, BCC, 2.87, 2),
    ]


def ice():
    # Each bond between two oxygens holds one hydrogen.
    along, across = [[1, 1, 1], [1, -1, -1]], [[1, -1, 1], [1, 1, -1]]
    cube, primitive, sheared = 6.35 * CUBIC, 6.35 * FCC_PRIMITIVE, 4.4 * SHEARED
    apart = [[[-1, 0.8, 0], [-1, -0.8, 0]], [[1, 0, 0.8], [1, 0, -0.8]]]
    return [
        molecules("cubic", cube, DIAMOND @ cube, [along] * 4 + [across] * 4),
        molecules("primitive", primitive, DIAMOND[0::4] @ primitive, [along, across]),
        molecules("sheared", sheared, BCC @ sheared, [along, across]),
        molecules("one_molecule", 3.2 * CUBIC, [[1.6, 1.6, 1.6]], [along]),
        # The oxygens are within the cutoff, the centres of charge are not.
        molecules("apart", 24.0 * CUBIC, [[8, 12, 12], [16, 12, 12]], apart),
    ]


def wet_platinum():
    """Water on the (100) and (111) faces. The top layer is the mirror."""

    def square(name, height):
        cell = np.diag([3.92, 3.92, height])
        metal = 3.92 * np.array(FCC) @ np.diag([1.0, 1.0, -1.0])
        bonds = [[[0.8, 0.1, 0.5], [-0.7, 0.3, 0.55]]]
        return molecules(name, cell, [[1.2, 0.8, 2.4]], bonds, metal)

    side = 3.92 / np.sqrt(2.0)
    hexagon = np.array([[1.5, -np.sqrt(0.75), 0], [1.5, np.sqrt(0.75), 0], [0, 0, 1]])
    hexagon = hexagon @ np.diag([side, side, 20.0])
    metal = [
        np.array([row + layer, row, 0]) / 3.0 @ hexagon - [0, 0, layer * 3.92 / np.sqrt(3.0)]
        for layer in range(3)
        for row in range(3)
    ]
    # One of the two molecules donates to its neighbours, the other to the
    # third neighbour and to the vacuum.
    oxygens = [[0.0, 0.0, 2.4], [side, 0.0, 3.1]]
    bonds = [
        [[1.0, 0.0, 0.25], [-0.5, np.sqrt(0.75), 0.25]],
        [[0.5, np.sqrt(0.75), -0.25], [0.0, 0.0, 1.0]],
    ]
    return [
        square("square", 20.0),
        # Images along the normal are within the cutoff as well.
        square("low", 12.0),
        molecules("hexagonal", hexagon, oxygens, bonds, metal),
    ]


def platinum_metal():
    return [
        crystal("cubic", [78] * 4, FCC, 3.92 * CUBIC),
        crystal("one_atom", [78], [[0, 0, 0]], 2.75 * CUBIC),
    ]


SETS = {
    # The well depth of the eOn kernel, 2.3149945 eV.
    "sw_eon": (stillinger_weber(2.16826 * 1.06767385), silicon),
    # The well depth of the paper, 3.4723e-12 erg.
    "sw_1985": (stillinger_weber(3.4723e-12 * 1e-7 / 1.602176634e-19), silicon),
    "sw_table": (stillinger_weber_table(), silicon_carbide),
    "tersoff_si": (tersoff(), silicon),
    "tersoff_sic": (tersoff(), silicon_carbide),
    "edip": (edip(), silicon),
    "lenosky": (lenosky(), silicon),
    "eam_al": (eam_al(), aluminium),
    "cuh2": (cuh2(), copper_hydrogen),
    "fehe": (fehe(), iron_helium),
    "sutton_chen": (sutton_chen(8.0), gold),
    "eam_cell": (voter_chen(), voter_metals),
    "tip4p": (tip4p(), ice),
    "spce": (spce(constant=0.0541015), ice),
    "tip4p_pt": (spce(metal=True), wet_platinum),
    "pt": (platinum(), platinum_metal),
}

# These end with a jump at the listed distances. The tests take differences of
# the energy, so no pair may be close enough to cross one.
JUMPS = {"sutton_chen": [8.0], "eam_cell": [5.555, 5.4120, 5.5155]}


def write(name):
    model, frames = SETS[name]
    lines = [
        "# Written by scripts/validation/image_sums.py. Do not edit by hand.",
        "# The docstring of that script describes the format and the units.",
        f"cutoff {float(model[1])!r}",
    ]

    def row(key, values):
        lines.append(" ".join([key, *(repr(float(v)) for v in np.ravel(values))]))

    for label, numbers, pos, cell in frames():
        assert all(clear_of(pos, cell, jump) for jump in JUMPS.get(name, [])), label
        count, magnitude, energy, forces, stress = evaluate(model, pos, cell, numbers)
        assert np.isfinite([energy, *forces.flat, *stress.flat]).all(), label
        lines.append(f"frame {label}")
        row("cell", cell)
        lines.append(f"terms {count}")
        row("magnitude", magnitude)
        row("energy", energy)
        if stress.any():
            row("stress", stress)
        for z, x, f in zip(numbers, pos, forces):
            row(f"atom {z}", [*x, *f])
        print(f"{name:12s} {label:10s} {count:7d} terms, sum of magnitudes {magnitude:10.3f} eV, energy {energy:.12f} eV")
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / f"{name}.txt").write_text("\n".join(lines) + "\n")


if __name__ == "__main__":
    for requested in sys.argv[1:] or SETS:
        write(requested)
