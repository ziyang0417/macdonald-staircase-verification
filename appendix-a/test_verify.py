"""Optional cross-checks. Run with python test_verify.py -v next to verify.py."""

import unittest
from itertools import combinations, permutations, product
from math import comb, prod

from sympy import QQ
from sympy.polys.fields import field
from sympy.polys.rings import ring

import verify as v


def multiply(series, start, end, coeffs, bound):
    """Multiply by a polynomial in u_start ... u_(end-1), truncated componentwise."""
    out = {}
    for power, value in series.items():
        degree = min(bound[i] - power[i] for i in range(start, end))
        for k, c in enumerate(coeffs[: degree + 1]):
            new = power[:start] + tuple(x + k for x in power[start:end]) + power[end:]
            out[new] = out.get(new, 0) + value * c
    return out


def product_coefficients(bound):
    """Direct sum over all orderings. Here x=-D and y=r_1."""
    n = len(bound) + 1
    R, x, y = ring("x0,x1", QQ)
    zero = (0,) * (n - 1)
    total = {}
    for order in permutations(range(n)):
        series = {zero: R.one}
        for i, j in combinations(order, 2):
            sign = 1 if i < j else -1
            series = multiply(
                series, min(i, j), max(i, j), (1 + sign * x, sign * y, 2 * sign * x), bound
            )
        for power, value in series.items():
            total[power] = total.get(power, R.zero) + value
    return total


def operator_coefficients(bound):
    """The n products of a-factors, with q, T and b independent."""
    n = len(bound) + 1
    R, q, T, b = ring("q,T,b", QQ)
    for i in range(n):
        series = {(0,) * (n - 1): R.one}
        for j in range(n):
            if i < j:
                series = multiply(series, i, j, (R.one, b, 1 - T), bound)
            elif j < i:
                series = multiply(series, j, i, (T, -b, T - 1), bound)
        yield series


class AppendixTests(unittest.TestCase):
    def test_normalizers(self):
        """Test the rank-two endpoint d=0 in a rational function field."""
        F, d = field("d", QQ)
        for n in range(1, 7):
            self.assertEqual(v.normalizer(n, F.zero), 1)
            expected = prod((1 - (-d) ** j) / (1 + d) for j in range(1, n + 1))
            self.assertEqual(v.normalizer(n, d), expected)

    def test_sharpness(self):
        """Theorem 1.2 at the specified trace, by exact rational evaluation."""
        trace = QQ(2, 3)
        row4 = (3 * trace - 2) / (8 * (trace - 1))
        row5 = (
            -(trace - 2)
            * (24 * trace**2 - 19 * trace - 14)
            / (16 * (trace - 1) * (trace**2 - trace - 1))
        )
        self.assertEqual(row4, 0)
        self.assertEqual(row5, QQ(-36, 11))

    def test_series(self):
        """Compare all 8+16+36 coefficient inputs with direct symbolic products."""
        F, q, T, b = field("q,T,b", QQ)
        R, x, y = ring("x0,x1", QQ)
        U, V = v.UV.gens
        count = 0
        for bound in (v.FOUR, v.FIVE, v.STAR):
            n = len(bound) + 1
            raw = product_coefficients(bound)
            multipliers = list(operator_coefficients(bound))
            self.assertEqual(
                raw[(0,) * (n - 1)],
                prod(
                    sum((1 + x) ** i * (1 - x) ** (k - 1 - i) for i in range(k))
                    for k in range(1, n + 1)
                ),
            )
            for power in product(*(range(t + 1) for t in bound)):
                with self.subTest(bound=bound, power=power):
                    actual = raw.get(power, R.zero)
                    self.assertEqual(actual, v.interval_sum(power, (x, y, 2 * x)))
                    lifted = v.UV.zero
                    for (i, j), c in actual.items():
                        self.assertEqual((i + j) % 2, 0)
                        k = (i + j) // 2
                        lifted += (
                            c * V**i * (U + 2 * V) ** j * 3**k * (U - V**2) ** (comb(n, 2) // 2 - k)
                        )
                    self.assertEqual(lifted, v.lifted_coefficient(power))
                    rest = tuple(a - c for a, c in zip(bound, power))
                    lam = (0,) + power + (0,)
                    expected = F.zero
                    for i, poly in enumerate(multipliers):
                        coeff = poly.get(rest)
                        if coeff:
                            expected += q ** (lam[i + 1] - lam[i]) * F(coeff)
                    if power == bound:
                        expected -= sum(T**j for j in range(n))
                    self.assertEqual(expected, v.shift_multiplier(bound, power, q, T, b, 1 - T))
                    count += 1
        self.assertEqual(count, 60)

    def test_resultants(self):
        """Recompute the actual Step 5 resultants with SymPy's general algorithm."""
        _, (h4, h5, hstar) = v.quadratic_inputs()
        for poly, name in ((h5, "1111"), (hstar, "1221")):
            with self.subTest(index=name):
                self.assertEqual(h4.resultant(poly), v.quadratic_resultant(h4, poly))


if __name__ == "__main__":
    unittest.main()
