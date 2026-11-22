#!/usr/bin/env python3
"""Exact second- and third-row branching certificates over QQ(q,t,Z)."""
from functools import cache
from math import prod

from sympy import QQ
from sympy.polys.fields import field
from sympy.polys.rings import ring


def check(actual, expected, label):
    if actual != expected:
        raise ArithmeticError(f"{label}: expected {expected}, obtained {actual}")
    print(f"PASS: {label}", flush=True)


def eta(x, q, t):
    return (x-1)*(q-x*t**2)/((q-x*t)*(x*t-1))


def branching(q, t, Z):
    """One-row coefficients and interlacing weights for (2m,m,0), Z=q^m."""
    @cache
    def a(j, x):
        return prod((1-t*q**i)*(1-x/q**i)/((1-q**(i+1))*(1-t*x/q**(i+1)))
                    for i in range(j)) * q**0

    @cache
    def weight(j, b):
        return a(j-b, Z)*a(b, Z)*prod(
            (1-t**2*Z*q**(j-2*b+h))*(1-t*Z**2*q**(1-b+h))
            /((1-t*Z*q**(j-2*b+h+1))*(1-t**2*Z**2*q**(-b+h)))
            for h in range(b))

    return a, weight


def series_quotient(numerator, denominator):
    quotient = []
    for i, term in enumerate(numerator):
        correction = sum(denominator[j]*quotient[i-j] for j in range(1,i+1))
        quotient.append((term-correction)/denominator[0])
    return quotient


def check_generic():
    _,q,t,Z = field("q,t,Z",QQ)
    a,weight = branching(q,t,Z)
    Y = t*Z**2
    c, a2 = a(1,Z), a(2,Z)
    eta_m, theta = eta(Z,q,t), eta(Z/q,q,t)
    alpha = eta_m*(a(1,Y)-c)
    H = eta_m*(a(2,Y)-a2)-c*alpha
    # The second boundary in the Pieri basis.
    check(weight(2,0)-a2, 0, "second boundary top coefficient")
    middle = weight(2,1)-c*alpha-a2*(eta(q*Z,q,t)+eta_m)-c**2+2*a2
    check(middle, alpha*(theta-1), "second boundary middle coefficient")
    bottom = weight(2,2)-theta*(c*alpha+a2*eta_m)
    check(bottom, theta*H, "second boundary bottom coefficient")

    check_third_row(q,t,Z,a,weight,alpha)


def check_third_row(q, t, Z, a, weight, alpha):
    # Coordinates in the basis p_m, u*p_{m-1} over QQ(q,t,Z)[u].
    _,u = ring("u", q.field.to_domain())
    e = 1+u
    rows = {0:(1+0*u,0*u), -1:(0*u,1+0*u)}
    for k in (1,2,3):
        correction = 1 if k==1 else u
        rows[k] = tuple(e*x-correction*eta(Z*q**(k-1),q,t)*y
                        for x,y in zip(rows[k-1],rows[k-2]))
    # For k<0, rows[k] represents u^(-k) p_{m+k}.
    for k in (-2,-3):
        rows[k] = tuple((e*x-u*y)/eta(Z*q**(k+1),q,t)
                        for x,y in zip(rows[k+1],rows[k+2]))
    denominator = [sum(a(b,Z)*a(j-b,Z)*u**b for b in range(j+1)) for j in range(4)]
    target = []
    for coordinate in (0,1):
        numerator = [sum(weight(j,b)*u**min(b,j-b)*rows[j-2*b][coordinate]
                         for b in range(j+1)) for j in range(4)]
        target.append(series_quotient(numerator, denominator)[3])
    a0 = target[0].get((1,),0)
    b0 = target[1].get((0,),0)/alpha
    E = (-Z**3*q**3*(q-t)*(q**2-t)*(q**3-t)*(t-1)*(q*t-1)*(q**2*t-1)
         /((q-1)**2*(q+1)*(q**2+q+1)*(q-Z*t)*(q**2-Z*t)*(q**3-Z*t)
           *(q+Z*t)*(q**3-Z**2*t**2)))
    check(target[0], a0*u*e, "third row: p_m coordinate")
    check(target[1], alpha*(b0*(1+u+u**2)+E*u), "third row: u*p_(m-1) coordinate")

    # For p_(m-1)/p_m = 1+r*u+s*u^2+..., the columns ue, h*R1, u*R1
    # have coefficient vectors (1,1,0), alpha*(1,1+r,1+r+s), alpha*(0,1,r).
    _,r,s = series_quotient([a(j,Z/q) for j in range(3)], [a(j,Z) for j in range(3)])
    minor = alpha**2*(r**2-r-1-s)
    check(minor, -alpha**2*eta(Z/q,q,t)*eta(Z/q**2,q,t), "third-row coefficient minor")
    determinant = E*minor
    candidates = ((t-q**2)*(t-q**3)*(q*t-1)*(q**2*t-1)
                  *(Z*t**2-q**2)*(Z*t**2-q**3))
    units = (q**5*Z**5*(Z-q)*(Z-q**2)*(Z-1)**2
             *(q-t)**3*(t-1)**3*(q-Z*t**2)**2)
    check(determinant.numer.monic(), (units*candidates).numer.monic(),
          "third-row determinant numerator and six candidate factors")


if __name__ == "__main__":
    check_generic()
