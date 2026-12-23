"""Arb interval certificates for three displayed finite-distance H2 bounds."""
from math import comb

from flint import arb, arb_mat, ctx

ctx.prec = 360
ctx.threads = 1
GAP = arb(3) / 8
ANGULAR_NORM = arb(2) / 3


def moment(power, cutoff=None, tail=False):
    if cutoff is None:
        return arb(power + 3).gamma() / arb(2) ** (power + 1)
    radius = cutoff
    if tail:
        incomplete_gamma = (2 * radius).gamma_upper(power + 3)
    else:
        incomplete_gamma = (2 * radius).gamma_lower(power + 3)
    return incomplete_gamma / arb(2) ** (power + 1)


def product_inner(left, right):
    rows, cols = left.nrows(), left.ncols()
    return sum(left[i, j] * right[i, j] for i in range(rows) for j in range(cols))


def response(order, cutoff=None):
    dimension = order + 2
    basis = arb_mat(dimension, order)
    generator = arb_mat(dimension, dimension)
    for j in range(1, dimension):
        if j <= order:
            basis[j, j - 1] = 1
            if cutoff is not None:
                basis[order + 1, j - 1] = -arb(j) / (order + 1) / cutoff ** (order + 1 - j)
        generator[j - 1, j] = j
        if j > 1:
            generator[j - 2, j] = 1 - j * (j + 1) // 2

    q = moment(0, cutoff)
    radial_mass = arb_mat([[moment(i + j, cutoff) / q for j in range(dimension)]
                           for i in range(dimension)])
    mass = basis.transpose() * radial_mass * basis
    energy = basis.transpose() * radial_mass * generator * basis
    d = (basis.transpose() * radial_mass).entries()[1::dimension]
    pairs = [(i, j) for i in range(order) for j in range(i, order)]

    def entry(i, j, u, v):
        return energy[i, u] * mass[j, v] + mass[i, u] * energy[j, v]

    operator = arb_mat([[entry(i, j, u, v) + (entry(i, j, v, u) if u != v else 0)
                         for u, v in pairs] for i, j in pairs])
    coeff = operator.solve(arb_mat([[d[i] * d[j]] for i, j in pairs]))
    radial_expansion = arb_mat(order, order)
    for index, (i, j) in enumerate(pairs):
        radial_expansion[i, j] = radial_expansion[j, i] = coeff[index, 0]
    polynomial = basis * radial_expansion * basis.transpose()
    forcing = arb_mat(dimension, dimension)
    forcing[1, 1] = 1
    residual = forcing - generator * polynomial - polynomial * generator.transpose()
    assert all(r.is_finite() for r in residual.entries())
    score = ANGULAR_NORM * product_inner(polynomial, radial_mass * forcing * radial_mass)
    # The Galerkin solution solves the exact variational projected equation.
    # Its lower bound is <D,h>. Its error is controlled by the strong residual.
    square = ANGULAR_NORM * product_inner(residual, radial_mass * residual * radial_mass)
    return score + square / (2 * GAP), polynomial


def upper_gain(distance, cutoff):
    q = moment(0, cutoff)
    p_tail = moment(0, cutoff, True)
    j = 1 / distance
    u = 1 / (distance - cutoff)
    eta_bad = (2 * u - j - 1 / (distance + 2 * cutoff)) / GAP
    eta_good = (u + 1 / (distance + cutoff) - j
                - 1 / (distance**2 + 4 * cutoff**2).sqrt()) / GAP
    assert 0 < eta_good < eta_bad < 1
    variance = 3 / (distance * (distance - cutoff)) ** 2
    slack = 1 / (4 * cutoff) - 1 / (2 * distance) - 2 * variance / (GAP * (1 - eta_bad))
    assert slack > 0
    damp = (2 * cutoff / distance) ** 2

    def angular_order(k, centered):
        i_range = range(1, k) if centered else range(k + 1)
        return sum(
            comb(2 * k, 2 * i) * moment(2 * i, cutoff) * moment(2 * (k - i), cutoff)
            / ((2 * i + 1) * (2 * (k - i) + 1))
            for i in i_range
        ) / (q**2 * distance ** (2 * k - 4))

    variance_tail = sum(angular_order(k, True) for k in range(3, 10))
    variance_tail += angular_order(10, False) / (1 - damp)
    dipole_upper, _ = response(6, cutoff)
    correction = dipole_upper + variance_tail / (2 * GAP)
    good = correction / (1 - eta_good)
    bad = correction / (1 - eta_bad) - slack * distance**6
    assert good > bad
    electron_charge_tail = 2 * p_tail * (j + 1 / (4 * cutoff))
    return good + distance**6 * (electron_charge_tail + overlap(distance))


def overlap(distance):
    return (1 + distance + distance**2 / 3) * (-distance).exp()


def lower_gain(distance):
    radius = arb(12)
    _, polynomial = response(5)
    n = polynomial.nrows() - 1
    # Drop the unused final basis coefficient. It is identically zero at infinite radius.
    a = arb_mat([[polynomial[i, j] for j in range(n)] for i in range(n)])
    mass, energy, forcing = arb_mat(n, n), arb_mat(n, n), arb_mat(n, 1)
    for i in range(1, n):
        forcing[i, 0] = moment(i + 1, radius) + radius**i * moment(1, radius, True)
        for j in range(1, n):
            mass[i, j] = moment(i + j, radius) + radius**(i + j) * moment(0, radius, True)
            energy[i, j] = (
                arb(i * j + 2) / 2 * moment(i + j - 2, radius)
                + radius**(i + j) * moment(-2, radius, True)
            )
    bernstein = arb_mat([[radius**j * comb(i, j) / comb(n - 1, j) for j in range(n)]
                         for i in range(n)])
    max_coefficient = max(x.abs_upper() for x in (bernstein * a * bernstein.transpose()).entries())
    amplitude = 2 * max_coefficient
    eps = 2 * amplitude / distance**3
    assert eps < 1
    drive = ANGULAR_NORM * product_inner(a, forcing * forcing.transpose())
    cost = 2 * ANGULAR_NORM * product_inner(a, energy * a * mass)
    z = 2 * distance
    tail = amplitude * (distance**2 * z.gamma_upper(6) + z.gamma_upper(8) / 8) / 120
    return 2 * (drive - tail) - cost / (1 - eps**2) - distance**6 * overlap(distance)


if __name__ == "__main__":
    for separation, published_low, published_high in [
        (24, "4.65681", "9.61123"),
        (32, "6.44635", "7.23956"),
        (64, "6.49828", "6.65351"),
    ]:
        distance = arb(separation)
        cutoff = arb("0.49") * distance if separation < 64 else 5 * distance.log()
        assert cutoff >= 2 and distance > 2 * cutoff and overlap(distance) < 1
        low, high = lower_gain(distance), upper_gain(distance, cutoff)
        assert arb(published_low) < low < high < arb(published_high)
        print(separation, low.str(28, radius=True), high.str(28, radius=True))
