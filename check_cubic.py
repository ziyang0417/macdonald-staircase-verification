"""Exact certificate for the cubic kernel exclusion.

Run with Python 3 and SymPy: python3 check_cubic.py
All calculations are over polynomial/rational-function rings or GF(11).
"""
from itertools import combinations, permutations

import sympy as sp


def require(condition, label):
    if not condition:
        raise ArithmeticError(f"failed: {label}")


def vandermonde(variables):
    return sp.prod(x - y for x, y in combinations(variables, 2))


def alternated_kernel(coefficients, variables, domain):
    """Return the alternant of the pair product by permuting exponent tuples."""
    degree = len(coefficients) - 1
    ring = dict(gens=variables, domain=domain)
    base = sp.Poly(1, **ring)
    for x, y in combinations(variables, 2):
        base *= sp.Poly(sum(c * x**(degree - j) * y**j
                            for j, c in enumerate(coefficients)), **ring)
    numerator = {}
    terms = base.as_dict(native=True).items()
    indices = range(len(variables))
    for order in permutations(indices):
        sign = (-1)**sum(order[i] > order[j] for i, j in combinations(indices, 2))
        for exponents, coefficient in terms:
            monomial = tuple(exponents[i] for i in order)
            numerator[monomial] = numerator.get(monomial, domain.zero) + sign * coefficient
    return sp.Poly.from_dict(numerator, **ring)


def residual_coefficient(variables, numerator, quotient, rank_shape, exponent, q, t):
    """Take [X^exponent] Delta(M_1-E) of quotient = numerator/Delta."""
    eigenvalue = sum(q**part * t**(len(variables) - i - 1)
                     for i, part in enumerate(rank_shape))
    value = -eigenvalue * numerator.coeff_monomial(exponent)
    for i, x in enumerate(variables):
        others = [y for j, y in enumerate(variables) if j != i]
        multiplier = sp.Poly((-1)**i * vandermonde(others)
                             * sp.prod(t * x - y for y in others), *variables)
        for shift, coefficient in multiplier.terms():
            beta = tuple(a - b for a, b in zip(exponent, shift))
            if min(beta) >= 0:
                value += coefficient * q**beta[i] * quotient.coeff_monomial(beta)
    return sp.expand(value)


def row(j, argument, q, t):
    """The coefficient a_j(argument) from the one-row formula."""
    return sp.prod((1-t*q**i)*(1-argument/q**i)
                   / ((1-q**(i+1))*(1-t*argument/q**(i+1)))
                   for i in range(j))


def eta(argument, q, t):
    return (argument-1)*(q-argument*t**2)/((q-argument*t)*(argument*t-1))


def cubic_remainder():
    """Compute the three coefficients of the linear form ell from the alternant."""
    q,t,A,D,h,alpha = sp.symbols("q t A D h alpha")
    variables = sp.symbols("x1:5")
    domain = sp.ZZ.poly_ring(A,D,h)
    numerator = alternated_kernel((D+1,A+h,A-h,D-1),variables,domain)
    quotient = numerator.exquo(sp.Poly(vandermonde(variables),*variables,domain=domain))
    coefficient = residual_coefficient(variables,numerator,quotient,(6,4,2,0),
                                       (8,5,4,1),q,t)
    # First divide exactly, then reduce in A by the monic first boundary.
    coefficient = sp.Poly(coefficient,q,t,A,D,h).exquo(
        sp.Poly(-8*(q-1),q,t,A,D,h)).as_expr()
    L = D**2+3
    b = A-(h+2)*D
    ring = sp.ZZ.poly_ring(q,t,h,alpha,D)
    boundary = sp.Poly(b**2+2*D*b+alpha*L,A,domain=ring)
    remainder = sp.Poly(coefficient,A,domain=ring).rem(boundary)
    normalized = sp.Poly(remainder.as_expr(),A,D).exquo(sp.Poly(L,A,D))
    require(set(normalized.monoms()) == {(1,1),(0,2),(0,0)},
            "cubic remainder is L times a form in AD, D^2, 1")
    return q,t,h,alpha, [normalized.coeff_monomial(mon) for mon in [(1,1),(0,2),(0,0)]]


def check_cubic():
    qs,ts,hs,alphas,coefficients = cubic_remainder()
    q,t = sp.QQ.frac_field(qs,ts).gens
    k = q.field
    Z = q**2
    Y = t*Z**2
    alpha = eta(Z,q,t)*(row(1,Y,q,t)-row(1,Z,q,t))
    h = row(1,Z,q,t)-1
    U = ((1+row(1,Z,q,t))*alpha-eta(Z,q,t)*(row(2,Y,q,t)-row(2,Z,q,t))) / (eta(Z/q,q,t)-1)
    Q = alpha*(Z-1)*(q-Z*t**2)*(Z**2*t**2+q)/((q-Z*t)*(q-Z**3*t**3))
    V = -(alpha+U)/2
    F = 3*alpha*U*V-(U+2*V**2)*Q
    evaluate = sp.lambdify((qs,ts,hs,alphas),coefficients,modules=[])
    r,s,c = evaluate(q,t,h,alpha)
    T = q*t-1
    P = q**3*t**2-1
    for coefficient in (r,s,c):
        require((T**3*P*coefficient).denom == k.ring.one,
                "denominators of the three coefficients of ell")
    B = q*t**2-1
    scale = 2*(q-1)**2*T**4*(q*t+1)**2*P**3
    form = r*3*V*(U+(h+2)*V)+s*3*V**2+c*(U-V**2)
    H = scale*(q**5*t**3-1)*F/(q**3*(q+1)*(q-t)*(t-1)*B**3)
    N = 2*T**2*scale*form/B

    # All quotients are taken generically; both cleared witnesses lie in Z[q,t].
    def integer_polynomial(expression):
        return sp.Poly(expression.as_expr(),qs,ts,domain=sp.ZZ)
    hp,np = map(integer_polynomial,(H,N))
    w = sp.Symbol("w")
    reduced = [sp.Poly(poly.as_expr().subs({qs: w, ts: 1-w}), w, modulus=11)
               for poly in (hp, np)]
    require([hp.total_degree(), np.total_degree()]
            == [poly.degree() for poly in reduced] == [17, 32], "total-degree preservation")
    require(reduced[0].gcd(reduced[1]).is_one, "coprime reduced cubic obstructions")
    print("Cubic: rank-four Schur residual, exact divisions, "
          "and degree-preserving coprimality modulo 11 passed.")


if __name__ == "__main__":
    check_cubic()
