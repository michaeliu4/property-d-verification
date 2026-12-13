#!/usr/bin/env python3
"""Optional exact replay of the identities in the written ramification proof.

The projective argument is in the ramification lemma. This script checks its polynomial
identities coefficientwise; it does not sample finite fields or parameters.
"""
import sympy as sp

if not __debug__:
    raise SystemExit("Run Python with assertions enabled.")
u, v, lam, nu, X, Y = sp.symbols("u v lam nu X Y")
A, B = u * (u**2 - 1), v * (v**2 - 1)
Phi = u*A*X**4 + 4*v*A*X**3*Y + 6*u*v*(u*v+1)*X**2*Y**2 + 4*u*B*X*Y**3 + v*B*Y**4
Psi = A*X**4 - 2*A*X**3*Y - 3*u*v*(u+v)*X**2*Y**2 - 2*B*X*Y**3 + B*Y**4
s, kappa = u*v*(u+v), u**2 + u*v + v**2 - 1
Delta = u**2*v**2*(u+v)**2*(u**2-1)*(v**2-1)*((u+v)**2-1)
q = s*lam**2 - 2*kappa*lam*nu + s*nu**2
C = s*kappa*lam**3 - 3*s**2*lam**2*nu + 3*s*kappa*lam*nu**2 + (s**2-2*kappa**2)*nu**3

def invariants(F):
    P = sp.Poly(F, X, Y)
    a, b, c, d, e = [P.coeff_monomial(X**(4-i)*Y**i) / sp.binomial(4, i) for i in range(5)]
    return a*e - 4*b*d + 3*c**2, a*c*e + 2*b*c*d - a*d**2 - b**2*e - c**3

def check(name, residual):
    assert sp.expand(residual) == 0, name
    print("OK " + name)

I, J = invariants(lam*Phi + 2*nu*Psi)
check("arc factorization", s**2*(s**2-kappa**2) - Delta)
check("I = 3s q", I - 3*s*q)
check("J = -s C", J + s*C)
check("elimination identity", s*C - (kappa*s*lam+(2*kappa**2-3*s**2)*nu)*q
      - 4*(kappa**2-s**2)*nu**2*(kappa*lam-s*nu))
# A polynomial identity implementing the relation kappa*lam = s*nu.
# No division by kappa, and no symbolic-substitution heuristic, is used.
check("projective contradiction identity", kappa**2*q - s*nu**2*(s**2-kappa**2)
      - (kappa*lam-s*nu)*(s*kappa*lam+(s**2-2*kappa**2)*nu))
r, t, m, n = sp.symbols("r t m n")
triple_I, triple_J = invariants((r*X+t*Y)**3*(m*X+n*Y))
check("I vanishes at a triple root", triple_I)
check("J vanishes at a triple root", triple_J)
print("All 7 polynomial identities verified exactly.")
