"""Independent exact-rational check of the full-space dipole residual enclosure."""
from math import factorial
from decimal import Decimal, localcontext
from flint import fmpq, fmpq_mat


def moment(power):
    return fmpq(factorial(power + 2), 2 ** (power + 1))


def as_decimal(value):
    with localcontext() as context:
        context.prec = 38
        return Decimal(int(value.numerator)) / Decimal(int(value.denominator))


def enclosure(order):
    # Project the differential equation in the quadratic-form inner product.
    # The hydrogen 1s radial measure is 4*r**2*exp(-2*r)*dr.
    def form(i, j):
        return fmpq(i * j + 2, 2) * moment(i + j - 2)

    def pair_entry(i, j, u, v):
        return form(i, u) * moment(j + v) + moment(i + u) * form(j, v)

    pairs = [(i, j) for i in range(1, order + 1) for j in range(i, order + 1)]
    matrix = fmpq_mat([
        [pair_entry(i, j, u, v) + (pair_entry(i, j, v, u) if u != v else 0)
         for u, v in pairs]
        for i, j in pairs
    ])
    forcing = fmpq_mat([[moment(i + 1) * moment(j + 1)] for i, j in pairs])
    coeff = matrix.solve(forcing)
    dimension = order + 1
    polynomial = fmpq_mat(dimension, dimension)
    for index, (i, j) in enumerate(pairs):
        polynomial[i, j] = polynomial[j, i] = coeff[index, 0]

    # Compute the strong residual by applying the l=1 radial generator to
    # each power. The zero coefficient of r**(-1) for j=1 is exact.
    applied = fmpq_mat(dimension, dimension)
    for j in range(1, dimension):
        applied[j - 1, j] = j
        if j > 1:
            applied[j - 2, j] = 1 - j * (j + 1) // 2
    residual = -applied * polynomial - polynomial * applied.transpose()
    residual[1, 1] += 1
    weight = fmpq_mat([[moment(i + j) for j in range(dimension)]
                       for i in range(dimension)])
    weighted_residual = weight * residual * weight
    angular_factor = fmpq(2, 3)
    norm_squared = angular_factor * sum(
        residual[i, j] * weighted_residual[i, j]
        for i in range(dimension) for j in range(dimension)
    )
    lower = angular_factor * sum(
        polynomial[i, j] * moment(i + 1) * moment(j + 1)
        for i in range(dimension) for j in range(dimension)
    )
    return lower, lower + fmpq(4, 3) * norm_squared, norm_squared


if __name__ == "__main__":
    for order in (1, 2, 4, 6, 8, 12):
        lower, upper, residual = enclosure(order)
        print(order, as_decimal(lower), as_decimal(upper), as_decimal(residual))
    assert fmpq(64990267054005, 10**13) <= lower <= upper <= fmpq(64990267056312, 10**13)
