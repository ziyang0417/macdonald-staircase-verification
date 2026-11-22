#!/usr/bin/env python3
"""Exclude the higher-height families by a univariate resultant, a parity test and two polynomial gcds."""
from math import prod

from sympy import Poly, QQ, ZZ, symbols
from sympy.polys.fields import field


def reduced_obstruction():
    _, q, t, z = field("q,t,Z", QQ)

    def a(j, x):
        return prod((1-t*q**i)*(1-x/q**i)/((1-q**(i+1))*(1-t*x/q**(i+1)))
                    for i in range(j))

    def eta(x):
        return (x-1)*(q-x*t**2)/((q-x*t)*(x*t-1))

    alpha = eta(z)*(a(1,t*z**2)-a(1,z))
    h = eta(z)*(a(2,t*z**2)-a(2,z))-a(1,z)*alpha
    u = (alpha-h)/(eta(z/q)-1)
    Q = alpha*(z-1)*(q-z*t**2)*(z**2*t**2+q)/((q-z*t)*(q-z**3*t**3))
    obstruction = -(3*alpha*u*(alpha+u)+(2*u+(alpha+u)**2)*Q)/2
    # This denominator stays a nonzero polynomial after Z=q^m.
    denominator = (q-1)**5*(q+1)**2*(q-t*z)**5*(q+t*z)**2*(q-t**2*z**2)**3*(q-t**3*z**3)
    if obstruction.denom.monic() != denominator.numer.monic():
        raise ArithmeticError("unexpected obstruction denominator")
    return obstruction.numer.monic()


def check(condition, name):
    if not condition:
        raise ArithmeticError(name)


def main():
    q, t, z = symbols("q t Z")
    h = Poly.from_dict(dict(reduced_obstruction().items()),(q,t,z),domain=ZZ)
    b = (t-q**2)*(t-q**3)*(q*t-1)*(q**2*t-1)*(z*t**2-q**2)*(z*t**2-q**3)
    # Take the resultant before Z=2^m. Its nonzero scalar content is immaterial.
    coefficient_ring = ZZ.poly_ring(z)
    at_two = [Poly(b.subs(q,2),t,domain=coefficient_ring),
              Poly(h.eval(q,2).as_expr(),t,domain=coefficient_ring)]
    check([f.degree() for f in at_two] == [Poly(b,t).degree(), h.degree(t)] == [8,16],
          "t-degrees under q=2")
    resultant = Poly(at_two[0].resultant(at_two[1]),z,domain=ZZ).primitive()[1]
    check(resultant.degree()==120 and resultant.terms()[-1][0]==(40,), "degree and order of the resultant")
    check(resultant.eval(16) != 0, "height four")
    # For m>=6 the remaining argument 2^(m-6) is an integer. After removing
    # the content, the polynomial at 64*Z is odd at every integer argument.
    s = resultant.exquo(Poly(z**40,z,domain=ZZ))
    at_64 = s.compose(Poly(64*z,z,domain=ZZ)).primitive()[1]
    check(at_64.set_modulus(2).is_one, "parity for every height at least six")

    field = QQ.frac_field(q)
    for m in (3,5):
        # Compose Z=q^m sparsely and use Gauss's lemma for the gcd in QQ(q)[t].
        terms = {}
        for (i,j,k), c in h.terms():
            index = i+m*k, j
            terms[index] = terms.get(index,0)+c
        hm = Poly.from_dict(terms,(q,t),domain=ZZ)
        bm = Poly(b.subs(z,q**m),q,t,domain=ZZ)
        gcd = Poly(bm.gcd(hm).as_expr(),t,domain=field).monic()
        expected = Poly((t-1)*(t-1/q) if m==3 else t-q**-2,t,domain=field)
        check(gcd==expected, f"height {m} common factor")
    print("The only candidate heights are 3 and 5, both on the excluded first-boundary locus.")


if __name__ == "__main__":
    main()
