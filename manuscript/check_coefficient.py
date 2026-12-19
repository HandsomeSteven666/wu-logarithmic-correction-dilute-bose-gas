#!/usr/bin/env python3
"""Numerical check of the homogeneous integrals, using only Python 3.

The proof evaluates the integrals analytically. Here we integrate both
two-variable formulas directly by Gauss-Legendre quadrature and compare
the results with those expressions. This is a numerical cross-check,
not a rigorous error estimate. No tuning to the closed forms is used.
"""
from math import cos, fsum, pi, sqrt


def quadrature(n):
    """n Gauss-Legendre nodes and weights on [0,1], n even."""
    if n % 2:
        raise ValueError("expected an even number of nodes")

    def polynomial(x):
        prev, curr = 1.0, x
        for degree in range(2, n+1):
            prev, curr = curr, ((2*degree-1)*x*curr - (degree-1)*prev)/degree
        derivative = n*(prev-x*curr)/(1.0-x*x)
        return curr, derivative

    for i in range(1, n//2+1):
        x = cos(pi*(i-0.25)/(n+0.5))
        for _ in range(30):
            p, dp = polynomial(x)
            x -= p/dp
            if abs(p/dp) < 5e-16:
                break
        else:
            raise ArithmeticError("Legendre root did not converge")
        _, dp = polynomial(x)
        w = 1.0/((1.0-x*x)*dp*dp)
        yield (1.0-x)/2.0, w
        yield (1.0+x)/2.0, w


def integrate(n):
    # Fold the half-line t>1 onto 0<t<1 by t -> 1/t.
    # Write x=2y^2-1 and t=1-z.  Split the square in y,z into
    # two triangles with radial variable r=max(y,z).  This avoids
    # a loss of accuracy at t=1, x=-1 in the unfactored formulas.
    pts = list(quadrature(n))
    a, d = [], []
    for r, wr in pts:
        for s, ws in pts:
            for y, z in [(r, r*s), (r*s, r)]:
                t = 1-z
                u = 1+t*t-t+2*t*y*y
                v = z*z+4*t*y*y
                sine_sq = 4*y*y*(1-y*y)
                factor = wr*ws*r*4*y*sine_sq/(v*u)
                d.append(factor*(1+t*t))
                a.append(factor*2*t*t*sine_sq/v)
    c = 4*pi
    return c**4*fsum(a)/(36*pi**4), c**4*fsum(d)/(24*pi**4)


def main():
    exact_a = (32*pi/9)*(7*pi/4-3*sqrt(3))
    exact_d = (16*pi/3)*(5*pi/6-sqrt(3))
    exact_w = 8*(4*pi/3-sqrt(3))
    print("nodes       A_0                D_0                W")
    for n in (12, 24, 48, 96):
        a, d = integrate(n)
        w = -(16*pi*pi+18*a-48*d)/(8*pi)
        print(f"{n:5d}     {a:16.12f}   {d:16.12f}   {w:16.12f}")
    print(f"formula   {exact_a:16.12f}   {exact_d:16.12f}   {exact_w:16.12f}")
    err = max(abs(a-exact_a), abs(d-exact_d), abs(w-exact_w))
    if not err < 2e-10:
        raise ArithmeticError(f"discrepancy {err}")
    print(f"Maximum absolute discrepancy in the last row: {err:.3g}")


if __name__ == "__main__":
    main()
