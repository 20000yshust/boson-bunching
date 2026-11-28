"""Reproduce the finite two-port witnesses with exact integer and rational arithmetic."""

from fractions import Fraction
from itertools import combinations
from math import factorial, prod
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "zh-verification"))
from check import integer_permanent, ryser, squared_modulus, ten_photon_gram


F = Fraction

# (copies at each pole, populations from south to north, latitude correction, tag weight)
DESIGNS = (
    (0, (4, 8, 8, 8, 8, 4), F(7, 20), F(201, 1000)),
    (0, (4, 8, 12, 12, 8, 4), F(1, 2), F(21, 100)),
    (0, (4, 10, 12, 12, 12, 10, 4), F(1, 2), F(22, 100)),
    (1, (8, 14, 18, 22, 26, 26, 26, 26, 26, 22, 18, 14, 8), F(1, 2), F(1, 4)),
)


def ring_latitudes(n, poles, populations, correction):
    used = poles
    for q in populations:
        assert q >= 2 and q % 2 == 0
        midpoint = F(2 * used + q, 2 * n)
        s = midpoint + correction * (2 * midpoint - 1) / n
        yield q, s
        used += q


def spatial_permanent(n, poles, rings):
    """Fock norm of the binary polynomial, keeping the two pole monomials implicit."""
    coefficients = [1]
    common_denominator = 1
    for index, (q, s) in enumerate(rings):
        left = s.numerator ** (q // 2)
        right = (-1) ** index * (s.denominator - s.numerator) ** (q // 2)
        updated = [0] * (len(coefficients) + q)
        for k, value in enumerate(coefficients):
            updated[k] += left * value
            updated[k + q] += right * value
        coefficients = updated
        common_denominator *= s.denominator ** (q // 2)
    numerator = sum(c * c * factorial(k + poles) * factorial(n - k - poles)
                    for k, c in enumerate(coefficients))
    return F(numerator, common_denominator ** 2)


def sector_factor(j):
    if j == 0:
        return F(1)
    if j == 1:
        return F(2)
    return 1 + F(j, 6 * (j - 1))


def witness_probabilities(poles, populations, correction, eps):
    n = 2 * poles + sum(populations)
    rings = tuple(ring_latitudes(n, poles, populations, correction))
    perm = spatial_permanent(n, poles, rings)
    a = 1 - eps
    weights = [(2 * eps / a) ** k / factorial(k) for k in range(n + 1)]
    scale = F(factorial(n), 2 ** n) * a ** n / perm
    lower = scale * sum(sector_factor(n - k) * w for k, w in enumerate(weights))
    # Azimuthal symmetry makes the two transverse covariance eigenvalues equal.
    assert all(q >= 4 for q, _ in rings)
    axial = (2 * poles + sum(q * (2 * s - 1) ** 2 for q, s in rings)) / n
    transverse = (1 - axial) / 2
    upper = scale * sum(weights) / ((1 - transverse) ** 2 * (1 - axial))
    baseline = F(2, n) ** n * perm
    return lower, upper, baseline


def ten_photon_coefficients():
    """Sum every principal permanent by order for both reference preparations."""
    spatial = ten_photon_gram()  # Raw, unnormalized columns in Z[exp(i*pi/3)].
    squared_lengths = [spatial[i][i][0] for i in range(10)]
    matched = [[squared_modulus(z) for z in row] for row in spatial]
    sums_a, sums_g = [], []
    for size in range(11):
        a = g = F(0)
        for inds in combinations(range(10), size):
            scale = prod(squared_lengths[i] for i in inds)
            re, im = ryser([[spatial[i][j] for j in inds] for i in inds])
            assert im == 0
            a += F(re, scale)
            g += F(integer_permanent([[matched[i][j] for j in inds] for i in inds]), scale ** 2)
        sums_a.append(a)
        sums_g.append(g)
    return sums_a, sums_g


def tagged_polynomial(sums, eps):
    n = len(sums) - 1
    return sum(x * (1 - eps) ** j * eps ** (n - j) for j, x in enumerate(sums))


def check_small_rings():
    """Compare both analytic certificates with the full tagged Gram permanent."""
    equator = [(1, 0, 0), (0, 1, 0), (-1, 0, 0), (0, -1, 0)]
    for poles in range(3):
        rows = equator + [(0, 0, 1), (0, 0, -1)] * poles
        n = len(rows)
        spatial = F(factorial(poles + 4) * factorial(poles), 8)
        for eps in (F(0), F(1, 5), F(1, 2)):
            num, den = eps.numerator, eps.denominator
            # For matched polarizations G_ij = (1 + r_i . r_j)/2.
            gram = [[(den - num) * (1 + sum(x * y for x, y in zip(r, s)))
                     + 2 * num * (i == j) for j, s in enumerate(rows)]
                    for i, r in enumerate(rows)]
            ratio = F(integer_permanent(gram), (2 * den) ** n) / spatial
            lower, upper, baseline = witness_probabilities(poles, (4,), F(0), eps)
            assert baseline == F(2, n) ** n * spatial
            assert lower <= ratio <= upper


def check():
    check_small_rings()
    sums_a, sums_g = ten_photon_coefficients()
    assert sums_a[-1] == 2520 and sums_g[-1] / sums_a[-1] == F(15311, 8960)
    eps = F(1, 4)
    signal = tagged_polynomial(sums_g, eps)
    reference = tagged_polynomial(sums_a, eps)
    assert signal / reference == F(135978433279, 121751175616)
    assert tagged_polynomial(sums_g, F(1, 20)) / sums_a[-1] == F(
        7589901092137095583, 6606028800000000000)
    scale = F(1, 5) ** 10
    print("10 photons, 25% labels, P_tag =", float(scale * signal),
          "equally tagged reference =", float(scale * reference),
          "identical untagged reference =", float(scale * sums_a[-1]))
    floors = {40: 105878, 48: 102525, 64: 110516, 256: 100244}
    ceilings = {40: 3052, 48: 2957, 64: 3190, 256: 2899}
    print("n  eps  ratio lower  ratio upper  P_id  P_signal lower  P_signal upper")
    for poles, populations, shift, eps in DESIGNS:
        n = 2 * poles + sum(populations)
        lower, upper, baseline = witness_probabilities(poles, populations, shift, eps)
        assert floors[n] < 100000 * lower < floors[n] + 1
        assert ceilings[n] - 1 < 1000 * upper < ceilings[n]
        assert 1 < lower < upper
        if n == 256:
            assert F(625, 10 ** 144) < lower * baseline <= upper * baseline < F(181, 10 ** 143)
        print(n, str(eps), format(float(lower), ".12f"), format(float(upper), ".12f"),
              *(format(float(x), ".8e") for x in (baseline, lower * baseline, upper * baseline)))


if __name__ == "__main__":
    check()
