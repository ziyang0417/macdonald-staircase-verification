#!/usr/bin/env python3
"""Exact calculations for Appendix A of
"Alternating pair product formulas for staircase Macdonald polynomials"
by Ziyang Jiang and Naihuan Jing (Propositions 5.1 and 5.2).

Run from the directory containing this file.

    python verify.py                  All eight groups
    python verify.py --appendix       The six symbolic appendix groups
    python verify.py --list           List group names
    python verify.py quadratic higher Select groups
    python verify.py --dump algebra   Also export the exact expressions

Python 3.10+ and SymPy 1.14.0 suffice. Every polynomial is recomputed.
The group 'samples' consists of separate finite checks.

In Steps 2-6, r means r_1 and H is the scalar in (A.1). The suffixes 4,
5 and star mean the multi-indices 111, 1111 and 1221, respectively.
H4, H5 and Hstar are the coefficient sums. The corresponding lowercase
names refer to primitive integral representatives of reduced numerators.
P denotes the numerator of J with Z independent in Step 6.
"""

import argparse
from collections import Counter
from functools import lru_cache
from itertools import combinations, permutations, product
from math import comb, prod
from pathlib import Path

import sympy
from sympy import QQ, ZZ
from sympy.polys.fields import field
from sympy.polys.rings import ring


def equal(observed, expected, label):
    """Always check equalities, even when the interpreter is run with -O."""
    if observed != expected:
        raise ArithmeticError(f"{label}\ncomputed: {observed}\nexpected: {expected}")


def check(condition, label):
    if not condition:
        raise ArithmeticError(label)


def save(directory, **expressions):
    if directory is not None:
        directory.mkdir(parents=True, exist_ok=True)
        for name, expression in expressions.items():
            path = directory / f"{name}.txt"
            text = str(expression) + "\n"
            if path.exists():
                if path.read_text(encoding="utf-8") != text:
                    raise FileExistsError(
                        f"Refusing to overwrite differing {path}. Choose a new --dump directory."
                    )
            else:
                with path.open("x", encoding="utf-8", newline="\n") as stream:
                    stream.write(text)


# Section 1. Compute [s_lambda] G_N by sorting the powers in the numerator.
def quadratic_schur(n, middle, last):
    """All Schur coefficients of G_N(x^2 + middle*xy + last*y^2).

    No Macdonald recurrence or elimination polynomial enters this calculation.
    Distinct exponents contribute with the sign of their sorting permutation.
    """
    powers = {(0,) * n: 1}
    for i, j in combinations(range(n), 2):
        updated = Counter()
        for row, coefficient in powers.items():
            for k, weight in enumerate((1, middle, last)):
                if weight:
                    new = list(row)
                    new[i] += 2 - k
                    new[j] += k
                    updated[tuple(new)] += coefficient * weight
        powers = updated
    schur = Counter()
    for row, value in powers.items():
        if len(set(row)) == n:
            sign = (-1) ** sum(i < j for i, j in combinations(row, 2))
            shape = tuple(x - i for x, i in zip(sorted(row, reverse=True), reversed(range(n))))
            schur[shape] += sign * value
    return schur


def normalizer(n, d):
    """Equation (1.3)."""
    # Write the constant term separately, including when d is a field zero.
    return prod(1 + sum((-d) ** k for k in range(1, j)) for j in range(1, n + 1))


def introduction(directory):
    """Sharpness in Theorem 1.2 and both exceptional kernels in rank three."""
    _, t = field("t", QQ)
    q = t**-3
    alpha = (q - t) * (1 + t) / (1 - q * t**2)
    coefficient = -(t**2 + 2 * t + 2 / t + t**-2)
    equal(2 + alpha, coefficient, "P_210 via (A.1)")
    # [s_111] m_21 = -2 and s_111 = m_111.
    for d in (t, 1 / t):
        row = quadratic_schur(3, -(d**2 + 1 / d), d)
        equal(row[2, 1, 0], normalizer(3, d), "wheel leading coefficient")
        equal(row[1, 1, 1], (coefficient - 2) * normalizer(3, d), "wheel example")

    # Both roots of 3d^2-2d+3 have d + 1/d = 2/3.
    R, d = ring("d", QQ)
    minimal = 3 * d**2 - 2 * d + 3
    witness = (3, 3, 2, 1, 1)
    for n in range(2, 6):
        row = quadratic_schur(n, (1 + d) / 2, d)
        monomial = quadratic_schur(n, -1, 0)  # G_N(x(x-y)) = m_delta.
        # First check the two displayed identities as rational functions
        # of d, then specialize to d=(1+2*sqrt(-2))/3 by exact reduction.
        if n >= 4:
            F = R.to_field()
            v = F(d) + 1 / F(d)
            total = F(normalizer(n, d))
            if n == 4:
                c = (3 * v - 2) / (8 * (v - 1))
                target = {(3, 1, 1, 1): 6 * c, (2, 2, 2, 0): 6 * c, (2, 2, 1, 1): c * (v + 2) / v}
                for shape in row.keys() | monomial.keys() | target.keys():
                    value = F(row[shape]) / total - monomial[shape]
                    equal(value, target.get(shape, F.zero), f"N=4 generic Schur row {shape}")
            else:
                value = F(row[witness]) / total - monomial[witness]
                equal(
                    value,
                    -(v - 2) * (24 * v**2 - 19 * v - 14) / (16 * (v - 1) * (v**2 - v - 1)),
                    "N=5 generic Schur row 33211",
                )
        norm = normalizer(n, d) % minimal
        check(norm, f"nonzero leading term in rank {n}")
        residual = {
            shape: (row[shape] - norm * monomial[shape]) % minimal
            for shape in row.keys() | monomial.keys()
        }
        if n < 5:
            check(not any(residual.values()), f"all Schur coefficients in rank {n}")
        else:
            equal((11 * residual[witness] + 36 * norm) % minimal, R.zero, "[s_33211] = -36/11")
            check(residual[witness], "sharpness witness is nonzero")
    print(
        "    Both orientations at q*t^3=1, N=3. All sharpness rows at N=2,3,4. [s_33211] = -36/11 at N=5"
    )


# Appendix A, Steps 1 and 3. Branching and the three-column minor.
def row(q, t, k, Y):
    """a_k(Y), with Y=q^n, from (2.2). The empty product is one."""
    answer = q**0
    for j in range(k):
        answer *= q * (1 - t * q**j) * (q**j - Y)
        answer /= (1 - q ** (j + 1)) * (q ** (j + 1) - t * Y)
    return answer


def eta(q, t, Y):
    return (Y - 1) * (q - Y * t**2) / ((q - Y * t) * (Y * t - 1))


def strip(q, t, Z, k, j):
    """w_{kj} for the intermediate partition (m+k-j,j)."""
    T = t * Z

    def omega(z):
        return (1 - t * z / q) / (1 - z)

    return (
        row(q, t, k - j, Z)
        * row(q, t, j, Z)
        * prod(omega(T * q ** (k - j - i)) / omega(T * Z * q ** (-i)) for i in range(j))
    )


def parameters(q, t, Z):
    """Use (A.1) without dividing by a restricted value of alpha."""
    T = t * Z
    b = Z * (1 - t) * (q - t) / (q - T)
    alpha = (
        -q
        * Z
        * (Z - 1)
        * (q - t)
        * (t - 1)
        * (q - Z * t**2)
        / ((q - 1) * (q - T) ** 2 * (q - T**2))
    )
    delta = eta(q, t, Z / q) - 1
    H = eta(q, t, Z) * (row(q, t, 2, t * Z**2) - row(q, t, 2, Z)) - row(q, t, 1, Z) * alpha
    return T, b, alpha, delta, H


def determinant_factor(q, t, Z):
    T = t * Z
    numerator = (
        -(q**3) * Z**3 * (q - t) * (q**2 - t) * (q**3 - t) * (t - 1) * (q * t - 1) * (q**2 * t - 1)
    )
    denominator = (
        (q - 1) ** 2
        * (q + 1)
        * (q**2 + q + 1)
        * (q - T)
        * (q**2 - T)
        * (q**3 - T)
        * (q + T)
        * (q**3 - T**2)
    )
    return numerator, denominator


def factors_of_B(q, t, Z):
    return (t - q**2, t - q**3, q * t - 1, q**2 * t - 1, Z * t**2 - q**2, Z * t**2 - q**3)


def six_factors(q, t, Z):
    return prod(factors_of_B(q, t, Z))


def branching(directory):
    """Generic rank-three branching, the projected column and all six factors."""
    F, q, t, Z = field("q,t,Z", QQ)
    T, b, alpha, delta, H = parameters(q, t, Z)
    a = [row(q, t, i, Z) for i in range(4)]
    w = [[strip(q, t, Z, k, j) for j in range(k + 1)] for k in range(4)]
    e = {i: eta(q, t, Z * q**i) for i in range(-2, 3)}
    equal(b, 1 - t + (q - 1) * a[1], "first operator coefficient")
    equal(T + b - 1, (Z - 1) * (q - Z * t**2) / (q - T), "T+b-1")
    equal(q * b * (T + b - 1), alpha * (q - 1) * (q - T**2), "operator and branching")
    for i in range(-2, 3):
        stated = (q**i * Z - 1) * (q ** (1 - i) - t * T) / ((q ** (1 - i) - T) * (q**i * T - 1))
        equal(e[i], stated, f"Pieri coefficient eta_{i}")
    equal(e[0], 1 + a[1] - row(q, t, 1, q * Z), "Pieri coefficient")
    equal(delta, row(q, t, 1, Z / q) - a[1], "first difference")
    equal(delta, q * Z * (q - t) * (t - 1) / ((q - T) * (q**2 - T)), "delta")
    for k in (1, 2, 3):
        # Compare the product printed in Step 1 with the quotient in strip().
        for j in range(k + 1):
            stated = (
                a[k - j]
                * a[j]
                * prod(
                    (1 - t * T * q ** (k - j - i - 1))
                    * (1 - T * Z * q ** (-i))
                    / ((1 - T * q ** (k - j - i)) * (1 - T**2 * q ** (-i - 1)))
                    for i in range(j)
                )
            )
            equal(w[k][j], stated, f"strip product ({k},{j})")
        equal(
            w[k][k], row(q, t, k, t * Z**2) * prod(e[-i] for i in range(k)), f"diagonal strip {k}"
        )

    # Work in the ordered basis u^j p_{m+k-2j}. Multiplication by e=1+u
    # moves a basis vector to two adjacent positions by the Pieri rule.
    def times_e(coords):
        k = len(coords) - 1
        out = list(coords) + [F.zero]
        for j, value in enumerate(coords):
            out[j + 1] += value * e[k - 2 * j]
        return out

    def times_denominator(coords, degree):
        # Expand sum_{i+j=degree} a_i a_j u^j in e^(degree-2j) u^j.
        out = [F.zero] * (len(coords) + degree)
        weights = []
        for j in range(degree // 2 + 1):
            c = a[j] * a[degree - j] - sum(
                d * comb(degree - 2 * i, j - i) for i, d in enumerate(weights)
            )
            weights.append(c)
            term = coords
            for _ in range(degree - 2 * j):
                term = times_e(term)
            for i, value in enumerate(term):
                out[j + i] += c * value
        return out

    rows = []
    for k in range(4):
        current = w[k].copy()
        for i in range(1, k + 1):
            correction = times_denominator(rows[k - i], i)
            current = [x - y for x, y in zip(current, correction)]
        rows.append(current)

    equal(rows[0], [F.one], "R0")
    equal(rows[1], [F.zero, alpha], "p_m R1")
    equal(rows[2], [F.zero, alpha * delta, H * e[-1]], "p_m R2")
    equal(w[2][1] + (2 - e[0] - e[1]) * a[2] - a[1] * (a[1] + alpha), alpha * delta, "middle row")

    # Subtract multiples of ue p_m and (e^2-u)u p_{m-1} to isolate u^2 p_{m-1}.
    # Their coordinates are (0,1,eta_0,0) and (0,1,eta_0+delta,eta_-1 eta_-2).
    def project(vector):
        top, first, second, third = vector
        equal(top, F.zero, "projection requires zero highest coordinate")
        return second - e[0] * first - delta * third / (e[-1] * e[-2])

    # Check each reduction in Step 3, separately from the complete convolution.
    cube = times_e(times_e(times_e(rows[0])))
    equal(
        project([F.one - cube[0]] + [-x for x in cube[1:]]),
        e[0] * (e[2] - 1),
        "p_(m+3) - (1+u)^3 p_m",
    )
    equal(project([F.zero, F.one, F.zero, F.zero]), -e[0], "u p_(m+1)")
    equal(project([F.zero, F.zero, F.zero, e[-1] * e[-2]]), -delta, "eta_(-1) eta_(-2) u^3 p_(m-3)")
    equal(project(times_e(rows[2])), H, "(1+u) p_m R2")
    times_u = [F.zero] + rows[1] + [F.zero]
    equal(project(times_u), alpha, "u p_m R1")
    square = times_e(times_e(rows[1]))
    equal(project([x - 2 * y for x, y in zip(square, times_u)]), -alpha, "(1+u^2) p_m R1")
    projected = project(rows[3])
    short = (
        a[3] * e[0] * (e[2] - 1)
        - w[3][1] * e[0]
        + w[3][2]
        - delta * e[0] * row(q, t, 3, t * Z**2)
        - a[1] * H
        - alpha * (a[1] ** 2 - a[2])
    )
    numerator, denominator = determinant_factor(q, t, Z)
    E = numerator / denominator
    equal(projected, short, "projection of the third row")
    equal(short, alpha * E, "factored E")

    # Reconstruct the entire third row in the span before forming a minor.
    # These are coordinates after multiplication by p_m. No restriction to C
    # has been made at this stage.
    last = e[-1] * e[-2]
    multiple = rows[3][3] / last
    first = rows[3][1] - multiple
    equal(
        rows[3],
        [
            F.zero,
            first + multiple,
            e[0] * first + (e[0] + delta) * multiple + E * alpha,
            last * multiple,
        ],
        "full third-row decomposition in Step 3",
    )

    # Also extract the first three rows of the determinant from p_{m-1}/p_m.
    second_ratio = row(q, t, 2, Z / q) - a[2] - a[1] * delta
    equal(delta**2 - e[-1] - second_ratio, -e[-1] * e[-2], "minor [u R1]_123 / alpha^2")
    den_eta = prod((q ** (k + 1) - T) * (T - q**k) for k in (1, 2))
    units = q**3 * Z**3 * (q - t) * (t - 1) * (Z - q) * (Z - q**2)
    equal(
        numerator * e[-1] * e[-2] * den_eta,
        -units * six_factors(q, t, Z),
        "six factors before restricting",
    )
    save(directory, alpha=alpha, delta=delta, H=H, E=E, B=six_factors(q, t, Z))
    print("    R0..R3 via Pieri, alpha, delta, H, E, the determinant and its six factors")


def identities(directory):
    """Lemma 4.1 and Appendix A, Steps 2, 4-6, including the even products."""
    _, d, r, r2, r3, u, g = field("d,r,r2,r3,u,g", QQ)
    D = (1 + d) / (1 - d)
    L, s = D**2 + 3, r + 2 * D
    A = -r * s / L
    U, V = s**2 / L, -D * s / L
    equal(L, 4 * normalizer(3, d) / (1 - d) ** 3, "C3")
    equal(U + 2 * V, -A, "U+2V")
    equal(U - V**2, 3 * U / L, "U-V^2")
    equal(U + 2 * V**2, 3 * U * (1 + D**2) / L, "C4 unit")
    equal(1 + D**2, 2 * (1 + d**2) / (1 - d) ** 2, "C4 factor")
    equal(
        (D**2, D * r, r**2), tuple(3 * z / (U - V**2) for z in (V**2, V * A, A**2)), "even products"
    )
    equal(normalizer(4, d), normalizer(3, d) * (1 - d) * (1 + d**2), "C4 recurrence")
    equal(normalizer(5, d), normalizer(4, d) * (1 - d + d**2 - d**3 + d**4), "C5 recurrence")
    # Temporarily use r,r2,r3 as arbitrary g(u),g(v),g(uv).
    edges = {(0, 1): r, (1, 2): r2, (0, 2): r3}
    edges.update({(j, i): -w for (i, j), w in list(edges.items())})
    total = sum(
        prod(1 + edges[i, j] for i, j in combinations(order, 2)) for order in permutations(range(3))
    )
    equal(total, 2 * (3 - r * r2 + r3 * (r + r2)), "the six orderings in (4.2)")

    coeff = [-D, r, r2, r3]

    def R(j):
        # -L R_j = [v^j](g(u)g(v) - g(uv)(g(u) + g(v))).
        convolution = sum(u**i * coeff[i] * coeff[j - i] for i in range(j + 1))
        return (convolution - (1 - u**j) * g * coeff[j]) / L

    equal(R(1), -r * ((1 - u) * g + D * (1 + u)) / L, "first functional row")
    equal(R(2) - (1 + u) * r2 * R(1) / r, u * (2 * D * r2 + r * r) / L, "second remainder (A.2)")
    equal(
        R(3) - (1 + u + u * u) * r3 * R(1) / r,
        u * (1 + u) * (2 * D * r3 + r * r2) / L,
        "third remainder (A.2)",
    )
    equal(
        (-D * (1 + u) + s * u / (1 + u)) / (1 - u),
        (r * u - D * (1 + u * u)) / (1 - u * u),
        "quadratic g on W=0",
    )
    kernel = u**2 - r * u / (D + 1) + d
    reverse = 1 - r * u / (D + 1) + d * u**2
    equal(
        (kernel + reverse) / (kernel - reverse),
        (r * u - D * (1 + u**2)) / (1 - u**2),
        "recovering g directly from the quadratic kernel",
    )
    # In the other case use r2 = r+s*delta, H = (r2/r)*alpha.
    equal((A - (r + s * u) * A / r) / u, U, "U from the second row when W != 0")
    # With p_m=(x+y)p_{m-1}, eliminate the second-variable shift at (z,1).
    _, q, t, tau, z, X, Y = field("q,t,tau,z,X,Y", QQ)
    op = ((t * z - 1) * X + (z - t) * Y) / (z - 1)
    shifted = ((t * z - 1) * (q * z + 1) * X + (z - t) * (z + q) * Y) / (z - 1)
    equal((z + q) * op - shifted, (q - 1) * (1 - t * z) * X, "cancellation of the second shift")
    equal(
        (z + q) * (1 + tau) - (1 + z) * (1 + q * tau),
        (q - 1) * (1 - tau * z),
        "eigenvalue difference",
    )
    a = (1 - tau * z) * (1 + q * z) / (1 - z**2)
    equal(
        a - (1 + (q - tau) * z + (1 - q * tau) * z**2),
        ((q - tau) * z**3 + (1 - q * tau) * z**4) / (1 - z**2),
        "two coefficients of a",
    )
    print("    (4.2), (A.2), even products, W=0 and W!=0 parameter identities")


# Appendix A, Step 4. Coefficients of the product and of the shifted operator.
@lru_cache(None)
def decompositions(exponents):
    """Choose a positive interval covering the first remaining exponent.

    The first nonzero entry forces the interval's left endpoint. Ordering
    the right endpoints uses each pair at most once. The exponent k records
    its multiplicity.
    """
    result = []
    edges = list(combinations(range(len(exponents) + 1), 2))

    def descend(left, start, chosen):
        if not any(left):
            result.append(tuple(chosen))
            return
        first = next(i for i, k in enumerate(left) if k)
        for idx in range(start, len(edges)):
            i, j = edges[idx]
            if i > first:
                break
            if i < first:
                continue
            for k in range(1, min(left[i:j]) + 1):
                rest = left[:i] + tuple(v - k for v in left[i:j]) + left[j:]
                descend(rest, idx + 1, chosen + [(i, j, k)])

    descend(exponents, 0, [])
    return tuple(result)


@lru_cache(None)
def order_counts(n, used):
    # positions[i] is the position of vertex i in this ordering.
    counts = Counter()
    for positions in permutations(range(n)):
        sign, plus = 1, 0
        for i, j in combinations(range(n), 2):
            if (i, j) in used:
                sign *= 1 if positions[i] < positions[j] else -1
            elif positions[i] < positions[j]:
                plus += 1
        counts[plus] += sign
    return counts


def interval_sum(exponents, g):
    """The unnormalized coefficient in the symmetrized product."""
    n = 1 + len(exponents)
    total = 0
    for parts in decompositions(exponents):
        used = tuple((i, j) for i, j, _ in parts)
        inactive = comb(n, 2) - len(used)
        weight = sum(
            c * (1 + g[0]) ** k * (1 - g[0]) ** (inactive - k)
            for k, c in order_counts(n, used).items()
            if c
        )
        total += weight * prod(g[k] for _, _, k in parts)
    return total


def shift_multiplier(target, power, q, T, b, a2):
    """Coefficient of a given power after the conjugated M_1 shift."""
    left = tuple(x - y for x, y in zip(target, power))
    if min(left) < 0:
        return 0
    n = 1 + len(power)
    extended = (0,) + power + (0,)
    value = 0
    for edges in decompositions(left):
        for i in range(n):
            if any(i not in (j, k) for j, k, _ in edges):
                continue
            term = q ** (extended[i + 1] - extended[i])
            term *= T ** (i - sum(k == i for _, k, _ in edges))
            for j, k, exponent in edges:
                term *= (1 if i == j else -1) * (b if exponent == 1 else a2)
            value += term
    if not any(left):
        value -= sum(T**j for j in range(n))
    return value


# Each order contributes factors 1 +/- g(z). Here x=-D and y=r.
# Only the row 1221 uses a degree-two term, and there g_2=2x.
_, x0, x1 = ring("x0,x1", QQ)
UV, U0, V0 = ring("U,V", QQ)
FOUR, FIVE, STAR = (1, 1, 1), (1, 1, 1, 1), (1, 2, 2, 1)


@lru_cache(None)
def lifted_coefficient(power):
    """Numerator coefficient times a common power of U-V^2.

    Pair each ordering with its reverse. For i+j=2k,
    (-D)^i r^j = V^i (U+2V)^j (3/(U-V^2))^k.
    The exponent floor(binomial(N,2)/2) clears the same denominator for
    every coefficient in a fixed rank, including the constant coefficient.
    """
    raw = interval_sum(power, (x0, x1, 2 * x0))
    if not raw:
        return UV.zero
    top = comb(1 + len(power), 2) // 2
    result = UV.zero
    for (i, j), c in raw.items():
        check((i + j) % 2 == 0, f"reversal parity in {power}")
        k = (i + j) // 2
        result += c * V0**i * (U0 + 2 * V0) ** j * 3**k * (U0 - V0**2) ** (top - k)
    return result


@lru_cache(None)
def normalized_coefficient(power):
    """A reduced numerator-denominator pair for [u^power] B_N^K."""
    p = lifted_coefficient(power)
    if not p:
        return UV.zero, UV.one
    d = lifted_coefficient((0,) * len(power))
    common = p.gcd(d)
    return p.exquo(common), d.exquo(common)


def substitute_ratio(numer, denom, U, V):
    """Simultaneous rational substitution with a single denominator."""
    if not numer:
        return U.field.zero
    if numer == denom:
        return U.field.one
    d = U.denom.lcm(V.denom)
    a = U.numer * d.exquo(U.denom)
    b = V.numer * d.exquo(V.denom)
    degree = max(i + j for p in (numer, denom) for i, j in p)
    powers = {k: (a**k, b**k, d**k) for k in range(degree + 1)}

    def evaluate(p):
        return sum(
            c * powers[i][0] * powers[j][1] * powers[degree - i - j][2] for (i, j), c in p.items()
        )

    return U.field.new(evaluate(numer), evaluate(denom))


def coefficient_sum(target, q, T, b, alpha, U, V):
    """Compute the coefficient sum for a multi-index from scratch."""
    equal(U + 2 * V, -alpha, "lifted rank-three constraint")
    grouped = {}
    for power in product(*(range(i + 1) for i in target)):
        frac = normalized_coefficient(power)
        if not frac[0]:
            continue
        # The second coefficient 1-T is used only for H_* on W=0.
        weight = shift_multiplier(target, power, q, T, b, 1 - T)
        if weight:
            grouped[frac] = grouped.get(frac, 0) + weight
    value = sum(weight * substitute_ratio(p, d, U, V) for (p, d), weight in grouped.items())
    return q * value / (alpha * (q - 1))


def J(q, T, b, U, V):
    return 3 * U * V * (q - T**3) - (U + 2 * V**2) * (T + b - 1) * (q + T**2)


def fourth_row(directory):
    """Check the 111 sum in Step 4 before either specialization."""
    _, q, T, b, U, V = field("q,T,b,U,V", QQ)
    a = -(U + 2 * V)
    for n in (4, 5):
        # Constant term (1+D)^binom(N,2) C_N(d), d=-(1+x0)/(1-x0).
        expected = prod(
            sum((1 + x0) ** j * (1 - x0) ** (k - 1 - j) for j in range(k)) for k in range(1, n + 1)
        )
        equal(interval_sum((0,) * (n - 1), (x0, x1, 2 * x0)), expected, f"constant term N={n}")

    values = {
        p: substitute_ratio(*normalized_coefficient(p), U, V) for p in product((0, 1), repeat=3)
    }
    values = {p: w for p, w in values.items() if w}
    equal(
        values,
        {(0, 0, 0): q**0, (0, 1, 1): a, (1, 1, 0): a, FOUR: a * (2 + 3 * U * V / (U + 2 * V**2))},
        "support in B_4^K",
    )
    weights = {p: shift_multiplier(FOUR, p, q, T, b, 1 - T) for p in values}
    equal(weights[0, 0, 0], -b * (T + b - 1) * (1 + T), "constant contribution")
    equal(weights[0, 1, 1], -b * (q - 1), "011 contribution")
    equal(weights[1, 1, 0], -(T**2) * b * (q - 1) / q, "110 contribution")
    equal(weights[1, 1, 1], (q - T**3) * (q - 1) / q, "111 contribution")
    # Use q b(T+b-1) = alpha (q-1)(q-T^2) exactly once.
    H4 = -(1 + T) * (q - T**2) + q * sum(values[p] * weights[p] for p in values if any(p)) / (
        a * (q - 1)
    )
    equal((U + 2 * V**2) * H4, J(q, T, b, U, V), "J from the coefficient sum")
    save(directory, H4_general=H4, J_general=J(q, T, b, U, V))
    print("    Constant terms for N=4,5; the four contributions to H[111] and the formula for J")


def quadratic_resultant(f, g):
    """Res_U(f,g) with f quadratic. Input variables must be ordered U,q,tau.

    Reduce g modulo f=aU^2+bU+c by Horner's rule. Multiplying by a at
    each step yields rU+s = a^(n-1)g mod f, n=deg(g). Multiplying the two
    root values then gives (c*r^2-b*r*s+a*s^2)/a^(n-1) by exact division.
    """
    R = f.ring.drop(0)

    def coefficients(poly):
        return [
            R.from_dict({(i, j): d for (power, i, j), d in poly.items() if power == k})
            for k in range(poly.degree() + 1)
        ]

    c, b, a = coefficients(f)
    G = coefficients(g)
    r, s, power = G[-1], G[-2], R.one
    for t in reversed(G[:-2]):
        power *= a
        r, s = a * s - b * r, power * t - c * r
    return (c * r**2 - b * r * s + a * s**2).exquo(power)


def restricted_gcd(polys, wheel):
    """Restrict the three *numerators* and compute their monic gcd in U."""
    # For tau=1 work over QQ(q). For q=tau^(-3) work over QQ(tau).
    name = "tau" if wheel else "q"
    field_q, z = field(name, QQ)
    ring_U, U = ring("U", field_q)
    gcd = ring_U.zero
    for p in polys:
        # p is stored in the integer polynomial ring ZZ[U,q,tau].
        terms = Counter()
        for (k, i, j), c in p.items():
            terms[k, j - 3 * i if wheel else i] += c
        row = ring_U.from_dict(
            {
                (k,): sum(c * z**power for (h, power), c in terms.items() if h == k)
                for k in range(p.degree() + 1)
            }
        )
        gcd = gcd.gcd(row)
    return gcd.monic(), z, U


def quadratic_inputs():
    """Construct the three sums and their reduced numerators in Z[U,q,tau]."""
    _, q, tau, U = field("q,tau,U", QQ)
    T, b = q * tau, q - tau
    alpha = (q - tau) * (1 + tau) / (1 - q * tau**2)
    V = -(alpha + U) / 2
    equal(q * b * (T + b - 1), alpha * (q - 1) * (q - T**2), "quadratic alpha")
    rows = [coefficient_sum(nu, q, T, b, alpha, U, V) for nu in (FOUR, FIVE, STAR)]
    equal((U + 2 * V**2) * rows[0], J(q, T, b, U, V), "H4 on W=0")
    integer_ring, _, _, _ = ring("U,q,tau", ZZ)
    polys = [h.numer.clear_denoms()[1].set_ring(integer_ring).primitive()[1] for h in rows]
    equal([p.degree() for p in polys], [2, 6, 6], "degrees in U")
    return rows, polys


def quadratic_case(directory):
    """Step 5. The common W=0 calculation in independent variables q,tau,U."""
    rows, polys = quadratic_inputs()
    print("    H[111], H[1111], H[1221] reconstructed; degrees in U = 2, 6, 6", flush=True)
    r5, rstar = (quadratic_resultant(polys[0], p) for p in polys[1:])
    Q, h = r5.ring.gens
    common = r5.gcd(rstar).primitive()[1]
    expected = (
        Q**10 * (Q - h) ** 7 * (h - 1) * (h + 1) ** 9 * (Q * h**2 - 1) ** 14 * (Q * h**3 - 1) ** 2
    )
    check(common in (expected, -expected), "gcd of the two bivariate resultants")
    print("    gcd = q^10 (q-tau)^7 (tau-1) (tau+1)^9 (q*tau^2-1)^14 (q*tau^3-1)^2")

    # Step 5 states that the equation for 1221 removes an extra factor.
    # Divide by the actual gcd and the two remaining copies of (tau+1).
    # This isolates a nonconstant cofactor without assuming its factorization.
    excess = r5.exquo(common).exquo((h + 1) ** 2).primitive()[1]
    equal(excess.degrees(), (15, 21), "extra cofactor degrees in q,tau")
    check(excess.gcd(rstar).is_ground, "the extra cofactor does not survive 1221")
    print("    1221 removes the extra cofactor of bidegree (15,21) from Res(111,1111)")

    ordinary, z, y = restricted_gcd(polys, False)
    equal(ordinary, y - 4, "specialized gcd, tau=1")
    wheel, t, y = restricted_gcd(polys, True)
    invalid = (t + 1) ** 4 / t**2
    allowed = (t + 1) ** 2 * (t**2 + 1) ** 2 / (t**2 * (t**2 - t + 1))
    equal(wheel, (y - invalid) * (y - allowed), "specialized gcd, q=tau^(-3)")

    # Reconstruct both orientations of the quadratic kernel.
    for t0, q0, root, ds in ((z**0, z, z**0 * 4, [z * 0]), (t, t**-3, allowed, [t, 1 / t])):
        A = (q0 - t0) * (1 + t0) / (1 - q0 * t0**2)
        v = -(A + root) / 2
        if t0 == 1:
            equal(v, z**0 * (-1), "t=1 gives V=-1")
        else:
            equal(invalid, (A + invalid) ** 2 / 4, "spurious root U=V^2")
            equal(3 * v**2 / (root - v**2), (t + 1) ** 2 / (t - 1) ** 2, "D squared")
        for d in ds:
            D = (1 + d) / (1 - d)
            s = -D * root / v
            r = s - 2 * D
            check(normalizer(5, d), "nonzero C5 on the surviving branch")
            equal(s**2 / (D**2 + 3), root, "U from d")
            equal(r / (D + 1), d**2 + 1 / d if d else q0**0, "coefficient A in K")
            equal(-r * s / (D**2 + 3), A, "recovered alpha")
            if d:
                equal(s, 2 * D * (t**2 + 1) / t, "s on the exceptional curve")
    save(
        directory,
        H4_W0=rows[0],
        H5_W0=rows[1],
        Hstar_W0=rows[2],
        h4=polys[0],
        h5=polys[1],
        hstar=polys[2],
        Res45=r5,
        Res4star=rstar,
        resultant_gcd=common,
        extra_1111=excess,
        gcd_tau1=ordinary,
        gcd_wheel=wheel,
    )
    print(
        "    Monic gcds at tau=1 and q=tau^(-3), the discarded root and both orientations verified"
    )


# Appendix A, Step 6 (W != 0). The second row fixes U.
def lift(q, t, Z):
    T, b, alpha, delta, H = parameters(q, t, Z)
    U = (alpha - H) / delta
    return T, b, alpha, U, -(alpha + U) / 2


def height_two(directory):
    """Step 6, m=2. Substitute Z=q^2 before reducing both fractions."""
    _, q, t = field("q,t", QQ)
    T, b, alpha, U, V = lift(q, t, q**2)
    h4, h5 = (coefficient_sum(nu, q, T, b, alpha, U, V) for nu in (FOUR, FIVE))
    equal((U + 2 * V**2) * h4, J(q, T, b, U, V), "rank four, m=2")
    common = h4.numer.gcd(h5.numer).monic()
    Q, t0 = common.ring.gens
    equal(common, Q**3 * (Q * t0**2 - 1), "common numerator for m=2")
    save(directory, H4_m2=h4, H5_m2=h5, gcd_m2=common)
    print("    m=2, gcd = q^3 (q*t^2-1)")


def larger_heights(directory):
    """Step 6, m>=3. Form P=num(J), S(q,Z), its value at q=2 and the final gcds."""
    _, q, t, Z = field("q,t,Z", QQ)
    T, b, _, U, V = lift(q, t, Z)
    P = J(q, T, b, U, V).numer
    B = six_factors(q, t, Z).numer
    # First eliminate t symbolically. Multiplicativity of the resultant
    # reduces the two-variable output to four linear and two quadratic inputs.
    R, t0, q0, z0 = ring("t,q,Z", ZZ)
    p0 = P.set_ring(R)
    factors = factors_of_B(q0, t0, z0)
    equal(prod(factors), B.set_ring(R), "product of the six factors")
    S = prod(f.resultant(p0) for f in factors)
    equal(S.degrees(), (216, 92), "bidegree of the full resultant in q,Z")
    print(f"    S(q,Z) has {len(S)} terms and bidegree (216,92)", flush=True)

    # Independently specialize first and use a single resultant. The t-degrees
    # do not drop at q=2, so the two orders of calculation must agree.
    b2, p2 = (poly.evaluate(0, 2) for poly in (B, P))
    equal((b2.degree(), p2.degree()), (B.degree(1), P.degree(1)), "specialization in q")
    S2 = b2.resultant(p2)
    equal(S.evaluate(0, 2).set_ring(S2.ring), S2, "two calculations of S(2,Z)")
    equal(S2.degree(), 92, "degree of S(2,Z)")
    (z,) = S2.ring.gens
    equal(S2.evaluate(0, 8), 0, "m=3 gives S(2,8)=0")
    # Optional stronger comparison. The proof needs only the input 8 below 16.
    equal([n for n in range(8, 16) if not S2.evaluate(0, n)], [8], "integer roots in [8,16)")
    # Check divisibility first. Shifting after exact division gives
    # S(2,16+Z)/(Z-16)^3. Verify *all* coefficients, including the constant.
    positive = S2.exquo((z - 32) ** 3).shift(16)
    equal(positive.degree(), 89, "degree of shifted quotient")
    check(all(positive.get((i,), 0) > 0 for i in range(90)), "positive shifted quotient")

    # Independent rational-root check by complete univariate factorization.
    _, factors = S2.factor_list()
    roots = {-p.get((0,), 0) / p[(1,)] for p, _ in factors if p.degree() == 1}
    equal({r for r in roots if r >= 8}, {QQ(8), QQ(32)}, "all rational roots >= 8")
    print("    deg_Z S(2,Z)=92; 90 positive coefficients; rational roots >=8 are 8 and 32")
    save(directory, P=P, S=S, S_at_2=S2, S_at_2_shifted_quotient=positive)

    # The primitive part q*t-1 or q^2*t-1 becomes monic after division by
    # its leading coefficient over QQ(q). The files retain the q-content.
    _, Q, t0 = ring("q,t", QQ)
    for m in (3, 5):

        def restrict(poly):
            return sum(c * Q ** (i + m * k) * t0**j for (i, j, k), c in poly.items())

        common = restrict(B).gcd(restrict(P)).monic()
        content = min(i for i, j in common)
        equal(common.exquo(Q**content), Q ** ((m - 1) // 2) * t0 - 1, f"last gcd for m={m}")
        save(directory, **{f"gcd_m{m}_in_Qqt": common})
        print(f"    m={m}, monic gcd over QQ(q)[t] = t - q^(-{(m - 1) // 2})")


# Independent finite checks. The proofs do not rely on sampled identities.
def singular_samples():
    """Check the exceptional odd minor in a local variable at q=3."""
    _, z = field("z", QQ)
    q = 3 * z**0

    def reduce(f):
        return f.numer.get((0,), 0) / f.denom[(0,)]

    def row(n):
        coefficients = [z**0]
        for k in range(n):
            coefficients.append(
                coefficients[-1]
                * (1 - t * q**k)
                * (1 - q ** (n - k))
                / ((1 - q ** (k + 1)) * (1 - t * q ** (n - 1 - k)))
            )
        return coefficients

    for j in range(1, 13):
        m, t = 2 * j + 1, q ** (-j) + z
        _, _, alpha, _, _ = parameters(q, t, q**m)
        p = [reduce(a) for a in row(m)]
        equal(p, p[::-1], f"regular symmetric row m={m}")
        equal(p[0], 1, "endpoint")
        coefficients = [reduce(alpha * a) for a in row(m - 1)]
        equal([i for i, a in enumerate(coefficients) if a], [j], f"odd component m={m}")
        # Divide alpha*u*p_(m-1) by p_m through u^(j+2) after specialization.
        # Here r[k] is [u^k] R_1, with no dependence on a generic inverse of alpha.
        r = [QQ(0)]
        for k in range(1, j + 3):
            r.append(coefficients[k - 1] - sum(p[i] * r[k - i] for i in range(1, k + 1)))
        check(not any(r[: j + 1]) and r[j + 1], f"order of R1 for m={m}")
        minor = [
            (int(i in (1, 2)), sum(r[i - a] for a in range(min(2, i) + 1)), r[i - 1])
            for i in (1, j + 1, j + 2)
        ]
        (a, b, c), (d, e, f), (g, h, k) = minor
        value = a * (e * k - f * h) - b * (d * k - f * g) + c * (d * h - e * g)
        equal(value, r[j + 1] ** 2, f"triangular odd minor for m={m}")
        num, den = determinant_factor(q, t, q**m)
        check(reduce(den / num), f"regular nonzero inverse E for m={m}")


def monomial_eigenvector(n, m, q, t):
    """Independent small-rank computation using only the first Macdonald operator.

    Expand (t*x_i-x_j)/(x_i-x_j) in the order x_1 >> ... >> x_n.
    For a choice of i and an input monomial, all powers needed to reach
    the requested monomial are determined by the exponents at j != i.
    """
    top = tuple(m * i for i in reversed(range(n)))
    total = sum(top)
    shapes = sorted(
        (
            p
            for p in product(range(top[0] + 1), repeat=n)
            if sum(p) == total
            and p == tuple(sorted(p, reverse=True))
            and all(sum(p[:h]) <= sum(top[:h]) for h in range(1, n))
        ),
        reverse=True,
    )
    entries = {p: set(permutations(p)) for p in shapes}

    def entry(output, source):
        value = 0
        for row in entries[source]:
            for i in range(n):
                weight = q ** row[i]
                for j in range(n):
                    if i == j:
                        continue
                    k = (output[j] - row[j]) * (1 if i < j else -1)
                    if k < 0:
                        break
                    if i < j:
                        weight *= t - 1 if k else t
                    elif k:
                        weight *= 1 - t
                else:
                    value += weight
        return value

    eigenvalue = sum((t * q**m) ** j for j in range(n))
    result = {top: QQ(1)}
    for mu in shapes[1:]:
        diagonal = entry(mu, mu)
        equal(
            diagonal, sum(q**a * t ** (n - 1 - j) for j, a in enumerate(mu)), "triangular diagonal"
        )
        check(eigenvalue != diagonal, f"nonresonant sample at {mu}")
        result[mu] = sum(v * entry(mu, nu) for nu, v in result.items()) / (eigenvalue - diagonal)
    return result


def strip_samples():
    """Exact polynomial samples using a monomial basis, independent of the elimination."""
    q, t = QQ(2), QQ(5)
    for m in range(1, 6):
        mac = monomial_eigenvector(3, m, q, t)

        # Compute all horizontal strips directly from box arms and legs,
        # without the rational strip expression used in branching().
        def box(shape, row, column):
            arm = shape[row] - column
            leg = sum(s >= column for s in shape[row + 1 :])
            return (1 - q**arm * t ** (leg + 1)) / (1 - q ** (arm + 1) * t**leg)

        def row_poly(n):
            coeffs = [QQ(1)]
            for k in range(1, n + 1):
                coeffs.append(
                    coeffs[-1]
                    * (1 - t * q ** (k - 1))
                    * (1 - q ** (n + 1 - k))
                    / ((1 - q**k) * (1 - t * q ** (n - k)))
                )
            return coeffs

        lam = (2 * m, m)
        for j in range(2 * m + 1):
            row = [QQ(0)] * (m + j + 1)
            for i in range(max(0, j - m), min(j, m) + 1):
                mu = (m + j - i, i)
                weight = prod(
                    box(mu, r, k) / box(lam, r, k)
                    for r in (0, 1)
                    for k in range(1, mu[r] + 1)
                    if k <= i or k > m
                )
                if j <= min(3, m):
                    equal(weight, strip(q, t, q**m, j, i), f"box formula for w_{{{j}{i}}}, m={m}")
                for k, value in enumerate(row_poly(mu[0] - i)):
                    row[i + k] += weight * value
            for k, c in enumerate(row):
                key = tuple(sorted((k, m + j - k, 2 * m - j), reverse=True))
                equal(c, mac.get(key, 0), f"strip decomposition m={m}, j={j}, k={k}")


def alternant_quotient(kernel):
    """Sum over the possible first vertex, independently of the coefficient tables."""

    @lru_cache(None)
    def numerator(X):
        if len(X) < 2:
            return 1
        total = 0
        for i, x in enumerate(X):
            Y = X[:i] + X[i + 1 :]
            value = (-1) ** i * numerator(Y)
            for y in Y:
                value *= kernel(x, y)
            total += value
        return total

    def evaluate(X):
        return numerator(X) * (QQ(1) / prod(x - y for x, y in combinations(X, 2)))

    return evaluate


def eigen_residual(poly, X, q, t, m):
    total = 0
    for i, x in enumerate(X):
        Y = X[:i] + (q * x,) + X[i + 1 :]
        coeff = prod((t * x - y) / (x - y) for y in X if y != x)
        total += poly(Y) * coeff
    return total - poly(X) * sum((t * q**m) ** j for j in range(len(X)))


def wheel_samples():
    """Spot checks only. Evaluate the alternant and the difference operator directly."""
    points = tuple(map(QQ, (3, 5, 7, 11, 13, 17)))
    u = QQ(2)
    q, t, beta = u ** (-3), u, -1 / u
    G = alternant_quotient(lambda x, y: (x - u * y) * (x - u ** (-2) * y))
    other = alternant_quotient(lambda x, y: (x - y / u) * (x - u**2 * y))

    def vandermonde(X):
        return prod(x - y for x, y in combinations(X, 2))

    def pfaffian(X):
        if not X:
            return 1
        x = X[0]
        return sum(
            (-1) ** (j - 1)
            * (x * x - y * y)
            / ((x - u * y) * (x - y / u))
            * pfaffian(X[1:j] + X[j + 1 :])
            for j, y in enumerate(X[1:], 1)
        )

    for n in range(2, 7):
        X = points[:n]
        equal(eigen_residual(G, X, q, t, 1), 0, f"wheel eigenvector N={n}")
        norm = normalizer(n, 1 / u)
        equal(eigen_residual(other, X, q, t, 1), 0, f"second wheel eigenvector N={n}")
        equal(G(X) / norm, other(X) / normalizer(n, u), f"normalized orientations N={n}")
        if n >= 3:
            wheel = (QQ(1), u, u**2) + X[3:]
            equal((G(wheel), other(wheel)), (0, 0), f"wheel vanishing N={n}")
        if n % 2 == 0:
            numerator = pfaffian(X) * prod((x - u * y) * (x - y / u) for x, y in combinations(X, 2))
            equal(
                G(X) / norm,
                numerator / vandermonde(X),
                f"Pfaffian N={n}",
            )
        else:
            # The alternant A_(n+1)(z,X) has degree at most 2n in z.
            # Extract its top coefficient by exact Lagrange interpolation.
            nodes = tuple(map(QQ, range(21, 22 + 2 * n)))
            leading = sum(
                G((z,) + X) * vandermonde((z,) + X) / prod(z - y for y in nodes if y != z)
                for z in nodes
            )
            equal(
                leading / normalizer(n + 1, 1 / u),
                vandermonde(X) * G(X) / norm,
                f"top coefficient of the even alternant N={n + 1}",
            )
            Y = (QQ(0),) + X
            equal(
                G(Y),
                G(X) * prod(X) * sum(beta**j for j in range(n + 1)),
                f"zero endpoint N={n + 1}",
            )


def direct_series():
    """Independent coefficient sums at a point where no H is zero.

    Direct truncated products over permutations. This makes no use of
    decompositions(), order_counts(), or the grouping of normalized coefficients.
    """
    _, dummy = field("dummy", QQ)
    one = dummy**0
    q, T, b = map(QQ, (2, 6, -1))
    D, r = QQ(2), QQ(-1)
    s, L = r + 2 * D, D**2 + 3
    alpha, U, V = -r * s / L, s * s / L, -D * s / L
    g = (-D, r, -2 * D)

    for target in (FOUR, FIVE, STAR):
        n = len(target) + 1
        zero = (0,) * (n - 1)

        def multiply(series, i, j, coeffs):
            """Multiply by a polynomial in u_i ... u_{j-1} and truncate."""
            out = Counter()
            for k, value in enumerate(coeffs):
                for e, c in series.items():
                    v = e[:i] + tuple(x + k for x in e[i:j]) + e[j:]
                    if all(a <= t for a, t in zip(v, target)):
                        out[v] += c * value
            return out

        total = Counter()
        for order in permutations(range(n)):
            term = {zero: QQ(1)}
            for i, j in combinations(range(n), 2):
                sign = 1 if order.index(i) < order.index(j) else -1
                term = multiply(term, i, j, (1 + sign * g[0], sign * g[1], sign * g[2]))
            total.update(term)
        value = -sum(T**j for j in range(n)) * total[target]
        for i in range(n):
            shifted = {
                p: c * q ** (e[i + 1] - e[i]) for p, c in total.items() for e in [(0,) + p + (0,)]
            }
            for j in range(n):
                if i < j:
                    shifted = multiply(shifted, i, j, (1, b, 1 - T))
                elif j < i:
                    shifted = multiply(shifted, j, i, (T, -b, T - 1))
            value += shifted[target]
        check(value, f"nontrivial sample for {target}")
        computed = coefficient_sum(target, *(one * z for z in (q, T, b, alpha, U, V)))
        equal(
            computed, one * value * q / (alpha * (q - 1) * total[zero]), f"direct series {target}"
        )


def samples(directory):
    """Finite samples only. Independent of the symbolic proofs."""
    strip_samples()
    print("    N=3, m=1..5: box branching vs. independent monomial eigenvectors at q=2,t=5")
    singular_samples()
    print("    Odd component at q=3, m=3,5,...,25: cancellation, triangular minor and E^(-1)")
    direct_series()
    print("    Three nonzero coefficient sums by direct truncated multiplication")
    wheel_samples()
    print("    Wheel at t=2, N=2..6: both kernels, eigenvalues, endpoints and Pfaffians")


GROUPS = {
    "intro": introduction,
    "branching": branching,
    "identities": identities,
    "four": fourth_row,
    "quadratic": quadratic_case,
    "m2": height_two,
    "higher": larger_heights,
    "samples": samples,
}


APPENDIX = ("branching", "identities", "four", "quadratic", "m2", "higher")


def main():
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("groups", nargs="*", help="run selected groups, in the order given")
    parser.add_argument("--list", action="store_true", help="list the groups and exit")
    parser.add_argument("--dump", type=Path, metavar="DIR", help="write exact expressions to DIR")
    parser.add_argument(
        "--appendix", action="store_true", help="run the symbolic checks for Appendix A only"
    )
    args = parser.parse_args()
    if args.list:
        for key, fn in GROUPS.items():
            print(f"{key:12} {fn.__doc__.strip().splitlines()[0]}")
        return
    if args.appendix and args.groups:
        parser.error("use either --appendix or explicit group names")
    todo = APPENDIX if args.appendix else (args.groups or list(GROUPS))
    for key in todo:
        if key not in GROUPS:
            parser.error(f"unknown group {key!r}. Choose from {', '.join(GROUPS)}.")
    print(f"SymPy {sympy.__version__} | exact arithmetic")
    for key in todo:
        print(f"[{key}]", flush=True)
        GROUPS[key](args.dump)
        print(f"PASS {key}", flush=True)
    if args.dump:
        print(f"Expressions written to {args.dump}")
    print(f"PASS {len(todo)}/{len(todo)} groups")


if __name__ == "__main__":
    main()
