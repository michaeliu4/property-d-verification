#!/usr/bin/env python3
"""Exact, characteristic-uniform ramification certificate for an A prism.

Requires SymPy. No floating point arithmetic, files, network, or randomness.
All checks use explicit exceptions and remain active under python -O.

The quartics Phi,Psi are the manuscript's ordinary coefficient generators.
Their Jacobian W=(Phi_X Psi_Y-Phi_Y Psi_X)/4 is a homogeneous sextic over
ZZ[u,v]. First compute its affine discriminant and the resultant of its
homogeneous partial derivatives by SymPy polynomial arithmetic.

A second method independently certifies the resultant: build the fixed
10-by-10 Sylvester matrix of the two binary quintics and evaluate its
determinant by integer fraction-free elimination. A maximum-weight
permutation calculation bounds its degree in each parameter by 40.
The proposed answer has the same bounds. Agreement on 41 distinct integer
values of each parameter proves equality over ZZ[u,v], by applying the
univariate root bound twice. No finite-field sampling is used in this proof.
The Sylvester matrix always retains all five-degree coefficient positions,
even at parameter values where a leading coefficient vanishes.

This is a homogeneous resultant, so nonvanishing excludes common zeros
of W_X,W_Y on the entire projective line, including [1:0]. The explicit
infinity-chart check below also records what happens when W(1,0)=0.
In characteristic p>=11, Delta!=0 makes the resultant nonzero. Thus W
has six distinct projective zeros over the algebraic closure. For the
coprime degree-four A pencil these are its six simple ramification points.
"""

from itertools import product

from sympy import Poly, ZZ, diff, expand, symbols


def require(condition, message):
    if not condition:
        raise ValueError(message)


def polynomial_equal(lhs, rhs, *variables):
    return Poly(lhs - rhs, *variables, domain=ZZ).is_zero


def sylvester_rows(first, second):
    """Fixed-degree Sylvester matrix, with coefficients in descending order."""
    m, n = len(first) - 1, len(second) - 1
    return (
        [[0] * i + list(first) + [0] * (n - 1 - i) for i in range(n)]
        + [[0] * i + list(second) + [0] * (m - 1 - i) for i in range(m)]
    )


def determinant_degree_bound(matrix, parameter):
    """Bound determinant degree by the largest nonzero permutation weight.

    An entry's weight is its polynomial degree in the chosen parameter.
    Dynamic programming over used columns maximizes the sum of weights;
    it does not compute a determinant or assume absence of cancellation.
    """
    size = len(matrix)
    states = {0: 0}
    for row in matrix:
        weights = [None if entry == 0 else Poly(entry, parameter).degree()
                   for entry in row]
        following = {}
        for mask, weight in states.items():
            for column, degree in enumerate(weights):
                if degree is None or mask & (1 << column):
                    continue
                new_mask = mask | (1 << column)
                following[new_mask] = max(
                    following.get(new_mask, -1), weight + int(degree))
        states = following
    require((1 << size) - 1 in states, "No nonzero determinant term")
    return states[(1 << size) - 1]


def integer_determinant(matrix):
    """Bareiss determinant with row pivoting; every division is checked."""
    work = [list(row) for row in matrix]
    size = len(work)
    previous, sign = 1, 1
    for column in range(size - 1):
        pivot_row = next((i for i in range(column, size)
                          if work[i][column]), None)
        if pivot_row is None:
            return 0
        if pivot_row != column:
            work[column], work[pivot_row] = work[pivot_row], work[column]
            sign = -sign
        pivot = work[column][column]
        for i in range(column + 1, size):
            for j in range(column + 1, size):
                numerator = (pivot * work[i][j]
                             - work[i][column] * work[column][j])
                value, remainder = divmod(numerator, previous)
                require(remainder == 0, "Nonexact Bareiss division")
                work[i][j] = value
            work[i][column] = 0
        previous = pivot
    return sign * work[-1][-1]


def main():
    u, v, X, Y = symbols("u v X Y")
    A, B = u * (u**2 - 1), v * (v**2 - 1)
    Phi = (u*A*X**4 + 4*v*A*X**3*Y + 6*u*v*(u*v+1)*X**2*Y**2
           + 4*u*B*X*Y**3 + v*B*Y**4)
    Psi = (A*X**4 - 2*A*X**3*Y - 3*u*v*(u+v)*X**2*Y**2
           - 2*B*X*Y**3 + B*Y**4)
    for form in (Phi, Psi):
        require(all(sum(monomial) == 4 for monomial in
                    Poly(form, X, Y, domain=ZZ[u, v]).monoms()),
                "Generator is not a homogeneous quartic")
    jacobian = Poly(diff(Phi, X)*diff(Psi, Y)
                    - diff(Phi, Y)*diff(Psi, X), X, Y, domain=ZZ[u, v])
    W = jacobian.exquo_ground(4).as_expr()
    sextic = Poly(W, X, Y, domain=ZZ[u, v])
    require(sextic.total_degree() == 6
            and all(sum(monomial) == 6 for monomial in sextic.monoms()),
            "Jacobian is not a homogeneous sextic")
    WX, WY = diff(W, X), diff(W, Y)
    require(polynomial_equal(X*WX + Y*WY, 6*W, u, v, X, Y),
            "Euler identity failed")
    print("Quartic generators, homogeneous sextic W, and Euler identity verified over Z[u,v].")

    Delta = u**2*v**2*(u+v)**2*(u**2-1)*(v**2-1)*((u+v)**2-1)
    expected_discriminant = -2**18 * 3**15 * Delta**5
    expected_resultant = 2**22 * 3**19 * Delta**5
    affine = Poly(W.subs(Y, 1), X, domain=ZZ[u, v])
    require(affine.degree() == 6, "Generic affine degree is not six")
    require(polynomial_equal(affine.discriminant(), expected_discriminant,
                             u, v), "Sextic discriminant identity failed")
    print("disc_t W(t,1) = -2^18 * 3^15 * Delta^5: exact polynomial computation passed.")

    first = Poly(WX.subs(Y, 1), X, domain=ZZ[u, v])
    second = Poly(WY.subs(Y, 1), X, domain=ZZ[u, v])
    require(first.degree() == second.degree() == 5,
            "Generic homogeneous partial degrees are not five")
    require(polynomial_equal(first.resultant(second), expected_resultant,
                             u, v), "Homogeneous partial-resultant identity failed")
    require(polynomial_equal(expected_resultant, -6**4*expected_discriminant,
                             u, v), "Resultant-discriminant normalization failed")
    print("Res_5,5(W_X,W_Y) = 2^22 * 3^19 * Delta^5: exact polynomial computation passed.")

    matrix = sylvester_rows(first.all_coeffs(), second.all_coeffs())
    bounds = tuple(determinant_degree_bound(matrix, parameter)
                   for parameter in (u, v))
    require(bounds == (40, 40), "Unexpected Sylvester determinant degree bounds")
    require(all(Poly(expected_resultant, parameter).degree() <= bound
                for parameter, bound in zip((u, v), bounds)),
            "Expected answer exceeds interpolation bounds")
    coefficients = [sextic.coeff_monomial(X**(6-i)*Y**i) for i in range(7)]
    coefficient_terms = [Poly(c, u, v, domain=ZZ).terms() for c in coefficients]
    grid = [range(-bound//2, -bound//2 + bound + 1) for bound in bounds]
    require(all(len(set(values)) == bound + 1
                for values, bound in zip(grid, bounds)), "Invalid interpolation grid")
    checks = 0
    for a, b in product(*grid):
        upowers, vpowers = [a**i for i in range(8)], [b**i for i in range(8)]
        values = [sum(int(c)*upowers[i]*vpowers[j] for (i, j), c in terms)
                  for terms in coefficient_terms]
        fvalues = [(6-i)*values[i] for i in range(6)]
        gvalues = [(i+1)*values[i+1] for i in range(6)]
        actual = integer_determinant(sylvester_rows(fvalues, gvalues))
        delta = a*a*b*b*(a+b)**2*(a*a-1)*(b*b-1)*((a+b)**2-1)
        require(actual == 2**22 * 3**19 * delta**5,
                "Integer Sylvester determinant failed at " + str((a, b)))
        checks += 1
    require(checks == 1681, "Unexpected interpolation grid size")
    print("Independent integer Bareiss check: 1681 grid points; bidegree bounds (40,40); polynomial identity certified by interpolation.")

    at_infinity = -2*u**2*(u**2-1)**2*(u+2*v)
    require(polynomial_equal(W.subs({X: 1, Y: 0}), at_infinity, u, v),
            "Infinity value failed")
    infinity_derivative = WY.subs({X: 1, Y: 0})
    simple_infinity = 12*u**2*v*(u**2-1)*(v**2-1)
    require(polynomial_equal((infinity_derivative-simple_infinity).subs(u, -2*v),
                             0, v), "Infinity derivative identity failed")
    print("Infinity check: W(1,0)=-2*u^2*(u^2-1)^2*(u+2*v); if u+2*v=0, W_Y(1,0)=12*u^2*v*(u^2-1)*(v^2-1).")
    print("For every p>=11 and Delta!=0, W has six distinct zeros on P^1 over F_pbar, including any root at infinity.")


if __name__ == "__main__":
    main()
