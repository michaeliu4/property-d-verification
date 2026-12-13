"""Check the displayed row table directly at p=3,5,7, including all affine images."""
from itertools import combinations, product


def representatives(p):
    h = (p - 1) // 2
    yield (h, h, h), {-h, h}
    if p >= 5:
        for b in range(1, h):
            yield (h - b, h, h, b), {2*b - h}
        yield (h, h, h - 1, 1), {h + 1}
        yield (h, h - 1, h, 1), {h + 2}
    if p == 7:
        yield (3, 3, 1, 0, 0, 2), {4}
        yield (3, 3, 0, 3), {0}


def table(p):
    h = (p - 1) // 2
    predicted = {}
    for row, missing in representatives(p):
        for d in range(1, p):
            for c in range(p):
                image = [0]*p
                for x, m in enumerate(row):
                    image[(d*x + c) % p] = m
                holes = {d*t % p for t in missing}
                assert predicted.setdefault(tuple(image), holes) == holes

    checked = 0
    nonfull = 0
    for row in product(range(h + 1), repeat=p):
        if sum(row) != 3*h:
            continue
        checked += 1
        terms = [x for x, m in enumerate(row) for _ in range(m)]
        sums = {sum(part) % p for part in combinations(terms, p)}
        holes = set(range(p)) - sums
        assert holes == predicted.get(row, set()), (p, row, holes)
        nonfull += bool(holes)
    assert nonfull == len(predicted)
    print(f"p={p}: {checked} rows checked, {nonfull} nonfull, exact table match")


if __name__ == "__main__":
    for prime in (3, 5, 7):
        table(prime)
