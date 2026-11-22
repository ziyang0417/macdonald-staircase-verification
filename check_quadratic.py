#!/usr/bin/env python3
"""Rank-five Schur residuals and their elimination for K=x²-Axy+By²."""
from functools import cache
from itertools import permutations
from sympy import Poly, QQ, cancel, symbols
from sympy.polys.rings import ring

kernel_ring, A, B = ring("A,B", QQ)
parameters, q, t = ring("q,t", QQ)
delta = (4, 3, 2, 1, 0)
targets = ((3, 3, 2, 1, 1), (3, 2, 2, 2, 1))
a, b = 1-q*t**2, (t+1)*(q-t)
ell, R, U = t+1, (q-1)*(q*t**2+1), q**2*t**3-1
S = ell*R


def check(condition, name):
    if not condition:
        raise ArithmeticError(name)


def partitions(total, size, bound):
    if not size:
        if not total:
            yield ()
        return
    for head in range(min(total, bound), -1, -1):
        for tail in partitions(total-head, size-1, head):
            yield (head, *tail)


def bounded_compositions(total, size):
    if not size:
        if not total:
            yield ()
        return
    for k in range(min(2, total)+1):
        for rest in bounded_compositions(total-k, size-1):
            yield (k, *rest)


def sign(exponents):
    return (-1)**sum(a < b for i, a in enumerate(exponents) for b in exponents[i+1:])


@cache
def pair_product(exponents):
    """Coefficient of the unalternated pair product, stripping its last variable."""
    n = len(exponents)
    if min(exponents) < 0 or max(exponents) > 2*(n-1):
        return kernel_ring.zero
    if n == 1:
        return kernel_ring.one
    return sum(((-A)**powers.count(1)*B**powers.count(2)*pair_product(
        tuple(e-2+k for e, k in zip(exponents, powers)))
        for powers in bounded_compositions(exponents[-1], n-1)), kernel_ring.zero)


def schur_kernel(shape):
    exponent = tuple(a+b for a, b in zip(shape, delta))
    return sum((sign(p)*pair_product(p) for p in permutations(exponent)), kernel_ring.zero)


def eigenrow(target, source):
    """[s_target](M_1-E_delta)s_source/(q-1) by alternant extraction.

    Expand (t*x_i-x_j)/(q*x_i-x_j) in the order x1 >> ... >> x5.
    A common q power clears the Laurent monomials before exact division.
    """
    exp = tuple(a+b for a, b in zip(target, delta))
    source_exp = tuple(a+b for a, b in zip(source, delta))
    shift = sum(exp)+len(exp)
    total = parameters.zero
    for p in permutations(source_exp):
        for i in range(len(exp)):
            power = shift+p[i]
            term = parameters(sign(p))
            for j in range(len(exp)):
                if j == i:
                    continue
                k = exp[j]-p[j] if i < j else p[j]-exp[j]
                if k < 0:
                    break
                if i < j:
                    power -= k+1
                    term *= t if not k else t-q
                elif k:
                    power += k-1
                    term *= q-t
            else:
                total += term*q**power
    if source == target:
        total -= q**shift*sum((q*t)**k for k in range(len(exp)))
    return total.exquo((q-1)*q**shift)


def normalize_kernel(shape, coefficient):
    """Divide the top and lower Schur rows by their two known factors.

    At each A^j, B^k(B+1)^(6-j-2k) has lowest term B^k.
    """
    divisor = B**2-B+1 if shape == delta else A*(A+B+1)
    stripped = coefficient.exquo((B-1)**2*divisor)
    h = {}
    for j in range(stripped.degree(0)+1):
        row = sum((c*B**k for (i,k), c in stripped.items() if i == j), kernel_ring.zero)
        for k in range((6-j)//2+1):
            value = row.get((0,k), 0)
            if value:
                h[j,k] = value
                row -= value*B**k*(B+1)**(6-j-2*k)
        check(not row, "normalized kernel Schur row")
    return h


def chart_polynomials():
    """Return the quadratic and two rank-five residuals in x=(B+1)^2/(B^2+1)."""
    ring_x, x = ring("x", parameters)
    scalar = 2*a*U
    lift = ring_x
    # V=A(B+1)/(B^2+1), Y=A^2/(B^2+1); these are scalar times V and Y.
    v = lift(2*a)*(lift(S)-lift(U)*x)
    y = -v-lift(b*U)*(3-x)
    end = lift(scalar)*x
    beta = lift(scalar)*(x-1)/2
    quadratic = (lift(2*a*S)*(lift(S)-lift(U)*x)
                 +lift(b*U**2)*x*(3-x)).exquo(lift(ell))
    rows = [ring_x.zero,ring_x.zero]
    for shape in partitions(sum(delta),len(delta),delta[0]):
        if any(sum(shape[:k]) > sum(delta[:k]) for k in range(1,len(delta))):
            continue
        weights = [eigenrow(target,shape) for target in targets]
        if not any(weights):
            continue
        kernel = ring_x.zero
        for (j,k), c in normalize_kernel(shape,schur_kernel(shape)).items():
            kernel += c*y**(j//2)*v**(j%2)*beta**k*end**(3-(j+1)//2-k)
        for i, weight in enumerate(weights):
            rows[i] += lift(weight*(a if shape == delta else -b))*kernel

    # All rows share the unit (B-1)^2(B^2-B+1)(B^2+1)^3.
    # The first boundary replaces A(A+B+1)/(B^2-B+1) by -b/a in every lower row.
    unit = b*a**2*U**2
    cubics = [row.exquo(lift(unit)) for row in rows]
    check(quadratic.degree()==2 and all(row.degree()==3 for row in cubics),
          "quadratic boundary and two cubic Schur residuals")
    return x, quadratic, cubics


def verify():
    x, quadratic, cubics = chart_polynomials()
    # At t=1 the two boundary values for x are 1 and 4.
    q_only = q.evaluate(t,1)
    lhs = (b*cubics[0].evaluate(x,4)).evaluate(t,1)
    expected = (-9*(q_only**3-1))*(8*a**2*U).evaluate(t,1)
    check(lhs == expected, "first normalized rank-five residual at t=1 and x=4")
    # Check the coordinates on the second surviving curve, without dividing by q t^2+1.
    ts = t.as_expr()
    wheel = {q.as_expr():ts**-3}
    tau = (ts+1)**2/ts
    check(cancel((S.as_expr()-U.as_expr()*tau).subs(wheel))==0
          and cancel((b.as_expr()+a.as_expr()*tau*(tau-2)).subs(wheel))==0,
          "boundary coordinates on the wheel curve")
    endpoint = B.as_expr()
    check(cancel((ts+1)**2*(endpoint**2+1)-(ts**2+1)*(endpoint+1)**2
                 -2*(endpoint-ts)*(endpoint*ts-1))==0,"wheel kernel endpoints")

    # The removed factors are nonzero on the generic branch.
    divisor = q**2*(q-t)*(t-1)*(q*t**2-1)*(q*t**3-1)**2*U**2
    inputs = []
    for cubic in cubics:
        quotient = quadratic.resultant(cubic).exquo(divisor)
        poly = Poly(quotient.as_expr(),q.as_expr(),t.as_expr(),domain=QQ)
        inputs.append(poly.clear_denoms(convert=True)[1].primitive()[1])
    w = symbols("w")
    reduced = [Poly(p.as_expr().subs({q.as_expr():w,t.as_expr():1-w}),w,modulus=11)
               for p in inputs]
    check([p.total_degree() for p in inputs]
          == [p.degree() for p in reduced] == [36,37], "degree-preserving restriction")
    check(reduced[0].gcd(reduced[1]).is_one, "coprime obstructions modulo 11")
    print("Quadratic: both exact Schur residuals, exceptional values on the two "
          "surviving curves, total degrees (36,37) and coprimality modulo 11 passed.")


if __name__ == "__main__":
    verify()
