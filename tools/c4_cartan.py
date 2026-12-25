"""Exact trivial multiplicities from the Cartan quotient for signed permutations.

For (row, column) use (a,b) = (16-row,column). The geometric interpretation
requires the bigraded comparison set out in the accompanying calculation.
No BGG data or type B dimensions enter the computation.
"""
from collections import defaultdict
from functools import lru_cache
from itertools import combinations, product
from math import comb, gcd
import sys

N = 16
COORDS = range(4)


def add(row, k, c):
    value = row.get(k, 0) + c
    if value:
        row[k] = value
    elif k in row:
        del row[k]


class Echelon:
    """Compute row rank over Q with primitive integer rows."""

    def __init__(self):
        self.pivots = {}

    def insert(self, row):
        while row:
            k = min(row)
            if k not in self.pivots:
                self.pivots[k] = row
                return
            pivot = self.pivots[k]
            if len(pivot) > len(row):
                self.pivots[k], row = row, pivot
                pivot = self.pivots[k]
            a, b = pivot[k], row[k]
            g = gcd(a, b)
            a, b = a // g, b // g
            if a != 1:
                row = {i: a * c for i, c in row.items()}
            for i, c in pivot.items():
                add(row, i, -b * c)
            if abs(a) > 1 and row:
                h = gcd(*row.values())
                if h > 1:
                    row = {i: c // h for i, c in row.items()}

    def rank(self):
        return len(self.pivots)


@lru_cache(None)
def compositions(d, n=4):
    if n == 1:
        return [(d,)] if d >= 0 else []
    return [(i,) + rest for i in range(d+1) for rest in compositions(d-i, n-1)]


def monomials(a, b, h, vector):
    """A negative sign on each of the last h coordinates.

    For a scalar monomial, match the chosen parity at every index. A vector
    monomial has one mismatch, at its value index k. A common zero of x_k
    and y_k must kill component k, so we omit monomials missing that pair.
    """
    for x, y in product(compositions(a), compositions(b)):
        mismatch = [i for i in COORDS if (x[i]+y[i]+(i >= 4-h)) % 2]
        if len(mismatch) == int(vector):
            k = mismatch[0] if vector else -1
            if not vector or x[k]+y[k]:
                yield x, y, k


def wall_rows(source):
    # Impose F_i=F_j when (x_j,y_j)=(x_i,y_i). Sign eigenvectors then
    # automatically satisfy F_i=-F_j on the corresponding negative wall.
    for i, j in combinations(COORDS, 2):
        rows = defaultdict(dict)
        for (x, y, k), t in source.items():
            if k != i and k != j:
                continue
            xx, yy = list(x), list(y)
            xx[i] += xx[j]
            yy[i] += yy[j]
            xx[j] = yy[j] = 0
            add(rows[tuple(xx), tuple(yy)], t, 1 if k == i else -1)
        yield from rows.values()


def block(a, b, h):
    """Compute dim P - rank([A;T]) + rank(A) in one sign character.

    A is the direct sum of the wall equations on F and H separately.
    T(F,H)=x.F+y.H. Multiples of contractions are already included,
    since multiplication by any polynomial preserves the wall conditions.
    """
    target = set(monomials(a, b, h, False))
    rank = Echelon()
    contractions = defaultdict(dict)
    count = 0
    for axis in (0, 1):
        source = {term: idx for idx, term in enumerate(
            monomials(a-1+axis, b-axis, h, True), count)}
        count += len(source)
        for row in sorted(wall_rows(source), key=len):
            rank.insert(row)
        for (x, y, k), t in source.items():
            xx, yy = list(x), list(y)
            (xx, yy)[axis][k] += 1
            key = tuple(xx), tuple(yy), -1
            assert key in target
            add(contractions[key], t, 1)
    constraints = rank.rank()
    for row in contractions.values():
        rank.insert(row)
    image = rank.rank() - constraints
    assert 0 <= image <= len(target)
    return dict(negative=h, target=len(target), source=count, wall_rank=constraints,
                augmented_rank=rank.rank(), multiplicity=len(target)-image)


def cell(row, column):
    assert 0 <= column <= row <= N
    a, b = N-row, column
    blocks = [block(a, b, h) for h in range((a+b) % 2, 5, 2)]
    assert sum(comb(4, t['negative']) * t['target'] for t in blocks) == comb(a+3, 3)*comb(b+3, 3)
    multiplicity = sum(comb(4, t['negative']) * t['multiplicity'] for t in blocks)
    return dict(row=row, column=column, blocks=blocks, multiplicity=multiplicity)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run with assertions enabled.')
    if len(sys.argv) != 3:
        raise SystemExit('Usage: python c4_cartan.py ROW COLUMN')
    print(cell(*map(int, sys.argv[1:])))
