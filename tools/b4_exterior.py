"""Exclude the two exterior powers of dimensions 84 and 126 in B4.

See data/verification/b4/exterior.md. Use integral wall tuples and
modular lower bounds on ranks in every relevant polynomial degree.
"""
from collections import Counter
from itertools import product
from math import comb, isqrt

from c4_adjoint import ZERO, graph, groebner, variable, vectors
import c4_315 as u


def third_walls():
    for i in range(4):
        for j in range(4):
            if i != j:
                yield {i: 1}, {j: 1}
        for j in range(i):
            for s in (-1, 1):
                yield {i: 1, j: s}, {i: 1, j: s}


def fourth_walls():
    for i, j in u.PAIRS:
        for t in (i, j):
            yield u.edge(i, j, 1), {t: 1}
        for k in range(4):
            if k not in (i, j):
                for s in (-1, 1):
                    yield u.combine((1, u.edge(i, k, 1)), (s, u.edge(j, k, 1))), {i: 1, j: s}


def third_generators():
    walls = list(third_walls())
    cut = len(walls)
    cols = [{(i+cut, ZERO): 1} for i in range(4)]
    for k, (row, wall) in enumerate(walls):
        for i, c in row.items():
            cols[i][k, ZERO] = c
        for a in range(2):
            cols.append({(k, variable(2*i+a)): v for i, v in wall.items()})
    return vectors(groebner(cols, cut))


def wedge(inputs, star):
    for f in inputs:
        for axis in range(2):
            row = {}
            for (i, m), v in f.items():
                assert sum(m) <= 15
                z = sum(x*y for x, y in zip(m, u.VARIABLES))
                for j in range(4):
                    if i == j:
                        continue
                    pair = {i, j}
                    if star:
                        pair = set(range(4)) - pair
                    k = u.PAIRS.index(tuple(sorted(pair)))
                    u.add(row, k*u.UNIT + z + u.VARIABLES[2*j+axis], v)
            yield row


def third_relations(fourth):
    # Wedge with a vector-valued covariant on the zero line.
    for m in product(*[(2*j, 2*j+1) for j in range(4)]):
        base = sum(u.VARIABLES[k] for k in m)
        for axis in range(2):
            yield {i*u.UNIT+base+u.VARIABLES[2*i+axis]: 1 for i in range(4)}
    # Wedge with an exterior-fourth-power covariant, then take the star.
    for f in fourth:
        for axis in range(2):
            row = {}
            for q, v in f.items():
                k, z = divmod(q, u.UNIT)
                assert u.degree(z) <= 15
                i, j = sorted(set(range(4)) - set(u.PAIRS[k]))
                for a, b in [(i, j), (j, i)]:
                    u.add(row, a*u.UNIT + z + u.VARIABLES[2*b+axis], v)
            yield row


def verify_quotient(walls, size, relations):
    equations = []
    columns = []
    for k, (row, wall) in enumerate(walls):
        equations.append(row)
        for d in range(2):
            columns.append({k*u.UNIT+u.VARIABLES[2*i+d]: c for i, c in wall.items()})
    count = len(equations)
    columns.extend(u.columns(equations, size))
    n = u.bound(columns, count)
    n.update(u.bound(relations, size))
    n.subtract({0: count, 1: -2*count, 2: count})
    for i in range(17):
        assert sum(c*comb(7+i-j, 7) for j, c in n.items() if j <= i) == 0


def verify():
    assert all(u.PRIME % p for p in range(2, isqrt(u.PRIME)+1))
    fourth = list(wedge(vectors(groebner(*graph(True))), False))
    fourth.extend(wedge(third_generators(), True))
    verify_quotient(fourth_walls(), 6, fourth)
    verify_quotient(third_walls(), 4, list(third_relations(fourth)))
    print('PASS B4 exterior powers 3 and 4 vanish through degree 16.', flush=True)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run with assertions enabled.')
    verify()
