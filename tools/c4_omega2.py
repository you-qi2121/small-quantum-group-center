"""Sp8 second fundamental multiplicities by exact Cartan restriction."""
from collections import defaultdict
from itertools import combinations
from math import comb
import sys

from c4_cartan import COORDS, Echelon, add, monomials


def wall_rows(source):
    """Represent the value by (z0,z1,z2,0) modulo constant tuples.

    The linear functional z_i-z_j is anti-invariant under (i j). The
    two forms z_i+z_j-2z_l with l outside {i,j} span the fixed dual
    space. Coordinate walls are already imposed in monomials().
    """
    for i, j in combinations(COORDS, 2):
        rows = defaultdict(dict)
        for (x, y, k), t in source.items():
            xx, yy = list(x), list(y)
            xx[i] += xx[j]
            yy[i] += yy[j]
            xx[j] = yy[j] = 0
            key = tuple(xx), tuple(yy)
            # For k=-1 scalar input, or k outside i,j, require fixed value.
            # On the exchanged columns require fixed sum and anti-fixed difference.
            target = rows[key, i if k == j else k]
            add(target, 3*t+i, 1)
            if j < 3:
                add(target, 3*t+j, -1)
            if k == i or k == j:
                sign = 1 if k == i else -1
                for l in COORDS:
                    if l == i or l == j:
                        continue
                    other = rows[key, 'difference', l]
                    add(other, 3*t+i, sign)
                    if j < 3:
                        add(other, 3*t+j, sign)
                    if l < 3:
                        add(other, 3*t+l, -2*sign)
        yield from rows.values()


def block(a, b, h):
    target = {term: idx for idx, term in enumerate(monomials(a, b, h, False))}
    numer = Echelon()
    for row in sorted(wall_rows(target), key=len):
        numer.insert(row)
    sizes = dict(negative=h, target=3*len(target), target_rank=numer.rank())
    dim = 3*len(target)-numer.rank()
    assert dim >= 0
    del numer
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
            s = target[key]
            for u in (0, 1, 2):
                add(contractions[3*s+u], 3*t+u, 1)
    constraints = rank.rank()
    for row in contractions.values():
        rank.insert(row)
    image = rank.rank() - constraints
    assert 0 <= image <= dim
    return dict(sizes, source=3*count, wall_rank=constraints,
                augmented_rank=rank.rank(), multiplicity=dim-image)


def cell(row, column):
    assert 0 <= column <= row <= 16
    a, b = 16-row, column
    blocks = [block(a, b, h) for h in range((a+b) % 2, 5, 2)]
    assert sum(comb(4, t['negative']) * t['target'] for t in blocks) == 3*comb(a+3, 3)*comb(b+3, 3)
    multiplicity = sum(comb(4, t['negative']) * t['multiplicity'] for t in blocks)
    return dict(row=row, column=column, blocks=blocks, multiplicity=multiplicity)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run with assertions enabled.')
    if len(sys.argv) != 3:
        raise SystemExit('Usage: python c4_omega2.py ROW COLUMN')
    print(cell(*map(int, sys.argv[1:])))
