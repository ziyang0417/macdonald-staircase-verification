"""Exact checks for the first rank-four boundary.

Run with Python 3 and SymPy. Target coefficients are extracted from the
first two branching rows, with all scalars in QQ(q,t,Z). The kernel
coefficient is a polynomial in its endpoint coefficients. The affine
bounds in the kernel calculation are verified for every degree n>=3
at once, with n=2 treated separately because its two middle indices
coincide.
"""
from itertools import permutations

import sympy as sp
from sympy.polys.fields import field


def require_equal(actual, expected, label):
    if actual != expected:
        raise ArithmeticError(f"{label}: expected {expected}, got {actual}")


def check_target():
    _, q, t, Z = field("q,t,Z", sp.QQ)

    def c(W):
        return (1-t)*(1-W)/((1-q)*(1-t*W/q))

    def eta(W):
        return (W-1)*(q-W*t**2)/((q-W*t)*(W*t-1))

    def hook(arm_power, leg):
        return (1-arm_power*t**(leg+1))/(1-q*arm_power*t**leg)

    c0, cp, kappa, kt, k3 = map(c, (Z, q*Z, t*Z**2, q*t*Z**2, t**2*Z**3))
    em, th = map(eta, (Z, t*Z**2))
    require_equal(c(q), 1, "height-one row coefficient")
    require_equal(th, 1+kappa-kt, "theta")
    alpha = em*(kappa-c0)
    Q = em*th*(k3-c0) - alpha*(em+1)

    for j in (1, 2, 3):
        psi = hook(1, 0)/hook(Z**j/q, j-1)
        for i in range(1, j):
            psi *= hook(Z**i/q, i)/hook(Z**i/q, i-1)
        expected = c(t**(j-1)*Z**j)
        for i in range(1, j):
            expected *= eta(t**(i-1)*Z**i)
        require_equal(psi, expected, f"staircase branching coefficient {j}")

    require_equal(hook(1, 0)/hook(Z, 0), cp, "nu1 branching coefficient 1")
    require_equal(
        hook(1, 0)*hook(Z/q, 1)/(hook(Z/q, 0)*hook(Z**2, 1)),
        kt*em, "nu1 branching coefficient 2",
    )

    # Each entry encodes a row contribution at a fixed x-degree.
    # (x-degree offset from 2*m, degree of P-row, yz-shift,
    #  prefactor, coefficient of y^(degree-1)*z in the P-row).
    m = sp.Symbol("m", integer=True, positive=True)
    F = [(0, m, 0, 1, c0),
         (-1, m+1, 0, c0, cp),
         (-1, m-1, 1, kappa*em, None)]
    nu1 = [(1, m, 0, 1, c0),
           (0, m+1, 0, cp, cp),
           (0, m-1, 1, kt*em, None)]
    nu2 = [(0, m+1, 0, 1, cp)]

    def row_coeff(rows, exponent):
        x, y, z = exponent
        value = 0
        for offset, degree, shift, prefactor, next_coefficient in rows:
            if x != 2*m + offset or y+z-2*shift != degree or z < shift:
                continue
            index = z-shift
            if index == 0:
                value += prefactor
            elif index == 1 and next_coefficient is not None:
                value += prefactor*next_coefficient
            else:
                raise ValueError(f"Unsupported row coefficient: {exponent}")
        return value

    def e1F(exponent):
        return sum(row_coeff(F, tuple(value - int(i == j)
                                      for i, value in enumerate(exponent)))
                   for j in range(3))

    def schur_coeff(monomial_coeff):
        # Exponents with a negative entry or first entry >= 2*m+2
        # give zero in all three branching rows and in e1*F.
        return (monomial_coeff((2*m, m, 1))
                - monomial_coeff((2*m+1, m-1, 1))
                - monomial_coeff((2*m, m+1, 0)))

    eps = schur_coeff(e1F)
    tau = (c0*schur_coeff(lambda e: row_coeff(nu1, e))
           + kappa*em*schur_coeff(lambda e: row_coeff(nu2, e)) + k3*em*th)
    require_equal(eps, c0**2+alpha, "target epsilon")
    require_equal(tau, c0**3+(2*c0+1)*alpha+Q, "target tau")
    require_equal(
        Q,
        -Z*q*(Z-1)**2*(q-t)*(t-1)*(q-Z*t**2)**2*(Z**2*t**2+q)
        / ((q-1)*(q-Z*t)**3*(q-Z**2*t**2)*(q-Z**3*t**3)),
        "factored Q",
    )
    require_equal(
        Q,
        alpha*(Z-1)*(q-Z*t**2)*(Z**2*t**2+q)
        / ((q-Z*t)*(q-Z**3*t**3)),
        "factored Q in terms of alpha",
    )


def sign(permutation):
    return (-1)**sum(x > y for i, x in enumerate(permutation)
                    for y in permutation[i+1:])


def residual_terms(b, c, d, alpha, Q):
    # b is the coefficient of xy*p_(m-1) in the normalized kernel.
    L3 = 1-d+d**2
    rho = b**2+(1+d)*b+alpha*L3
    multiple = (1-d)**2*(b*(1+d)+2*c*(1+d**2))*rho
    reduced = (1-d)**2*L3*(alpha*b*(1+d)-(1+d**2)*Q)
    return rho, multiple, reduced


def check_kernel():
    n = sp.Symbol("n", integer=True)
    b, c, d, alpha, Q = sp.symbols("b c d alpha Q")

    def nonnegative_for_all_n(expr, lower_n):
        poly = sp.Poly(expr, n)
        if poly.degree() > 1:
            raise ArithmeticError(f"Expected affine expression: {expr}")
        return poly.nth(1) >= 0 and poly.eval(lower_n) >= 0

    def largest_affine(candidates, lower_n):
        for x in candidates:
            if all(nonnegative_for_all_n(x-y, lower_n) for y in candidates):
                return x
        raise ArithmeticError(f"Affine order is not uniform: {candidates}")

    def smallest_affine(candidates, lower_n):
        return -largest_affine([-x for x in candidates], lower_n)

    def alternate_endpoint_coefficient(degree, k, ell, lower_n):
        endpoints = {0: 1, 1: k, degree-1: ell, degree: d}
        if degree == 2:
            require_equal(k, ell, "coincident middle coefficients when n=2")

        def product_coefficient(exponents):
            ex, ey, ez = exponents
            require_equal(sp.expand(ex+ey+ez-3*degree), 0, "total exponent")
            lower = largest_affine((0, degree-ex, ey-degree), lower_n)
            upper = smallest_affine((degree, 2*degree-ex, ey), lower_n)
            if nonnegative_for_all_n(lower-upper-1, lower_n):
                return 0
            width = sp.expand(upper-lower)
            if not width.is_Integer or width < 0:
                raise ArithmeticError(f"Nonconstant width: {width}")
            total = 0
            for shift in range(int(width)+1):
                i = lower+shift
                j = 2*degree-ex-i
                h = degree+i-ey
                total += sp.prod(endpoints[sp.expand(index)] for index in (i, j, h))
            return total

        weights = [
            k*sum((-d)**h for h in range(j))
            + ell*sum((-1)**h*d**(h-1) for h in range(j, 4))
            for j in (1, 2, 3)
        ]
        exponents = (2*degree, degree, 1)
        total = 0
        for perm in permutations(range(3)):
            for j, a_j in enumerate(weights):
                shifted = tuple(exponents[perm[i]]-int(i == j) for i in range(3))
                total += sign(perm)*a_j*product_coefficient(shifted)
        return total

    L3 = 1-d+d**2
    S4 = (1-d)*(1+d**2)
    C3 = (1-d)*L3
    C4 = C3*S4
    for degree, c0, minimum in ((n, c, 3), (sp.Integer(2), 1, 2)):
        eps = c0**2+alpha
        tau = c0**3+(2*c0+1)*alpha+Q
        k, ell = c0+d+b, 1+d*c0+b
        omega = alternate_endpoint_coefficient(degree, k, ell, minimum)
        actual = S4*C3*eps+omega-C4*tau
        _, multiple, reduced = residual_terms(b, c0, d, alpha, Q)
        require_equal(sp.expand(actual+multiple-reduced), 0, f"kernel residual n={degree}")


def check_normalization():
    _, r, D, alpha, Q, c = field("r,D,alpha,Q,c", sp.QQ)
    B, L = r+2*D, D**2+3
    d, b = (D-1)/(D+1), -B/(D+1)
    rho, _, reduced = residual_terms(b, c, d, alpha, Q)
    require_equal(rho, (r*B+alpha*L)/(D+1)**2, "rank-three relation")
    raw_fourth = alpha*D*B+(D**2+1)*Q
    C3 = (1-d)*(1-d+d**2)
    require_equal(reduced, -(1-d)**3*C3*raw_fourth/2,
                  "rank-four scalar modulo the rank-three relation")
    U = B**2/L
    # alpha+U=2*D*B/L follows from r*B=-alpha*L.
    alpha_plus_U = 2*D*B/L
    obstruction = -(3*alpha*U*alpha_plus_U+(2*U+alpha_plus_U**2)*Q)/2
    require_equal(obstruction, -3*U*raw_fourth/L, "scalar obstruction")



if __name__ == "__main__":
    check_target()
    check_kernel()
    check_normalization()
    print("Rank-four boundary: all exact symbolic checks passed.")
