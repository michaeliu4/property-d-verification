#!/usr/bin/env python3
"""Exact replay of the grid and quartic identities used to select triples.

This is deliberately independent of the finite-field searches.  All identities
are over Z, hence remain valid in every characteristic p >= 11.
"""

from itertools import combinations
from fractions import Fraction
from math import comb


def add(*points):
    return tuple(sum(point[j] for point in points) for j in (0, 1))


def restricted_sums(block, size):
    return {add(*choice) for choice in combinations(block, size)}


def edit(block, old, new):
    return (set(block) - {old}) | {new}


def moment_symbol(points, weights):
    assert len(points) == len(weights)
    for degree in range(4):
        for y_degree in range(degree + 1):
            x_degree = degree - y_degree
            value = sum(
                weight * x**x_degree * y**y_degree
                for (x, y), weight in zip(points, weights)
            )
            assert value == 0, (degree, x_degree, y_degree, value)
    return [
        Fraction(
            comb(4, y_degree)
            * sum(
                weight * x ** (4 - y_degree) * y**y_degree
                for (x, y), weight in zip(points, weights)
            ),
            24,
        )
        for y_degree in range(5)
    ]


O = (0, 0)
M = (1, 0)
J = {O, M, (2, 0), (0, 1), (1, 1)}
C = J | {(0, 2)}
D = J | {(1, 2)}
E = J | {(1, -1)}


def check_triple_grids():
    second_difference = [1, -2, 1]
    for name, block, shift in (
        ("C", C, (1, 1)),
        ("D", D, (1, 1)),
        ("E", E, (1, 0)),
    ):
        grid = [add(shift, (i, j)) for i in range(3) for j in range(3)]
        assert set(grid) <= restricted_sums(sorted(block), 3), name
        weights = [
            second_difference[i] * second_difference[j]
            for i in range(3)
            for j in range(3)
        ]
        # Coefficient order is X^4, X^3Y, X^2Y^2, XY^3, Y^4.
        assert moment_symbol(grid, weights) == [0, 0, 1, 0, 0], name
        print(f"PASS {name} triple grid gives X^2Y^2")


def check_held_pair_memberships_needed_in_section_3():
    z = (2, -1)
    cases = {
        # D-(0,0)+z: X^2Y^2-XY^3 = XY^2(X-Y).
        "D-minus-origin-plus-z": (
            edit(D, O, z),
            [1, -2, 1, -1, 1, 1, -1, 0, 1, -2, 1, 0],
            [0, 0, 1, -1, 0],
        ),
        # D-(1,0)+z: Y^2(2X-Y)^2.
        "D-arc": (
            edit(D, M, z),
            [0, 4, -8, 4, 1, -8, 10, -3, 4, -8, 4, 0],
            [0, 0, 4, -4, 1],
        ),
    }
    for name, (block, weights, expected) in cases.items():
        points = sorted(restricted_sums(sorted(block), 2))
        assert moment_symbol(points, weights) == expected, name
        assert expected[:2] == [0, 0] and expected[2] != 0
        print(f"PASS {name} has exact Y-order two")

    transformed_E = {(2 - x - y, y) for x, y in E}
    assert transformed_E == edit(D, (1, 2), z)
    print("PASS D-(1,2)+z is an affine image of E")


if __name__ == "__main__":
    check_triple_grids()
    check_held_pair_memberships_needed_in_section_3()
    print("All assembly-membership checks passed over Z.")
