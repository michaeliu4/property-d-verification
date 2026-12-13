#!/usr/bin/env python3
"""Exact symbolic replay of the four prism-triple determinants.

This script uses a tiny bivariate polynomial implementation over Q and
has no third-party dependencies.  It checks the arc and one-triple prism determinants and two auxiliary minors.
"""

from fractions import Fraction


# A polynomial is {(u exponent, v exponent): rational coefficient}.
def clean(poly):
    return {m: c for m, c in poly.items() if c}


def add(left, right):
    out = dict(left)
    for monomial, coefficient in right.items():
        out[monomial] = out.get(monomial, Fraction(0)) + coefficient
    return clean(out)


def neg(poly):
    return {m: -c for m, c in poly.items()}


def sub(left, right):
    return add(left, neg(right))


def mul(left, right):
    out = {}
    for (i, j), a in left.items():
        for (k, ell), b in right.items():
            monomial = (i + k, j + ell)
            out[monomial] = out.get(monomial, Fraction(0)) + a * b
    return clean(out)


def scale(poly, scalar):
    scalar = Fraction(scalar)
    return clean({m: scalar * c for m, c in poly.items()})


def power(poly, exponent):
    out = {(0, 0): Fraction(1)}
    base = poly
    while exponent:
        if exponent & 1:
            out = mul(out, base)
        base = mul(base, base)
        exponent //= 2
    return out


ONE = {(0, 0): Fraction(1)}
U = {(1, 0): Fraction(1)}
V = {(0, 1): Fraction(1)}


def product(*factors):
    out = ONE
    for factor in factors:
        out = mul(out, factor)
    return out


def determinant(matrix):
    """Subset dynamic programming determinant, exact over Q[u,v]."""
    size = len(matrix)
    assert size and all(len(row) == size for row in matrix)
    states = {0: ONE}
    for row in range(size):
        next_states = {}
        for mask, coefficient in states.items():
            for column in range(size):
                if mask & (1 << column):
                    continue
                inversions = sum(
                    1 for old in range(column + 1, size)
                    if mask & (1 << old)
                )
                term = mul(coefficient, matrix[row][column])
                if inversions & 1:
                    term = neg(term)
                new_mask = mask | (1 << column)
                next_states[new_mask] = add(
                    next_states.get(new_mask, {}), term
                )
        states = next_states
    return states[(1 << size) - 1]


def point_add(left, right):
    return add(left[0], right[0]), add(left[1], right[1])


def point_sub(left, right):
    return sub(left[0], right[0]), sub(left[1], right[1])


def eval_monomial(point, monomial):
    i, j = monomial
    return mul(power(point[0], i), power(point[1], j))


def evaluation_matrix(points, monomials):
    return [
        [eval_monomial(point, monomial) for monomial in monomials]
        for point in points
    ]


def minor(matrix, rows, columns):
    return [[matrix[i][j] for j in columns] for i in rows]


def check(name, actual, expected):
    difference = sub(actual, expected)
    if difference:
        raise AssertionError(f"{name} failed: residual {difference}")
    print(f"PASS {name}")


def main():
    zero = {}
    half = Fraction(1, 2)
    q = scale(U, half), scale(V, half)
    a = ONE, zero
    b = zero, ONE
    d = point_sub(a, b)
    points = [
        q,
        (scale(q[0], 3), scale(q[1], 3)),
        point_add(a, q),
        point_sub(a, q),
        point_add(b, q),
        point_sub(b, q),
        point_add(d, q),
        point_sub(d, q),
    ]

    even2 = [(0, 0), (2, 0), (1, 1), (0, 2)]
    odd3 = [(1, 0), (0, 1), (3, 0), (2, 1), (1, 2), (0, 3)]
    even4 = even2 + [(4, 0), (3, 1), (2, 2), (1, 3), (0, 4)]

    matrix_even2 = evaluation_matrix(points, even2)
    matrix_odd3 = evaluation_matrix(points, odd3)
    matrix_even4 = evaluation_matrix(points, even4)

    low_actual = determinant(minor(matrix_even2, [0, 1, 2, 3], range(4)))
    low_expected = scale(power(V, 3), -2)
    check("lower-even determinant", low_actual, low_expected)

    odd_actual = determinant(
        minor(matrix_odd3, [0, 2, 3, 4, 5, 6], range(6))
    )
    odd_expected = scale(
        product(U, V, add(U, ONE), add(U, V), sub(V, ONE)),
        Fraction(3, 2),
    )
    check("odd determinant", odd_actual, odd_expected)

    # Omit x^3 y, which is column 5 in even4.
    arc_columns = [0, 1, 2, 3, 4, 6, 7, 8]
    arc_actual = determinant(minor(matrix_even4, range(8), arc_columns))
    arc_expected = scale(
        product(
            power(U, 2),
            power(V, 2),
            sub(U, ONE),
            add(U, ONE),
            add(U, V),
            sub(V, ONE),
            add(V, ONE),
        ),
        -24,
    )
    check("A-prism full-even determinant", arc_actual, arc_expected)

    # Omit the constant, which is column 0 in even4.
    r_columns = list(range(1, 9))
    r_actual = determinant(minor(matrix_even4, range(8), r_columns))
    r_expected = scale(
        product(
            power(U, 3),
            power(V, 3),
            power(add(U, V), 3),
            sub(add(add(power(U, 2), mul(U, V)), power(V, 2)), scale(ONE, 3)),
        ),
        Fraction(-27, 8),
    )
    check("R-prism full-even determinant before u=1", r_actual, r_expected)

    print("All four exact determinant identities verified over Q[u,v].")


if __name__ == "__main__":
    main()
