"""Exact calculations for the C4 total-degree 15 sign restrictions.

See data/verification/c4/sign.md. Run with Python 3.10+ with assertions enabled.
"""
from collections import defaultdict
from functools import lru_cache
from math import gcd


@lru_cache(None)
def compositions(n, d=4):
    if d == 1:
        return [(n,)]
    return [(k,) + tail for k in range(n+1) for tail in compositions(n-k, d-1)]


def rational_rank(equations):
    """Sparse row operations over the integers with rational pivots."""
    basis = {}
    for row in sorted(equations, key=len):
        row = dict(row)
        while row:
            k = min(row)
            if k not in basis:
                basis[k] = row
                break
            p = basis[k]
            h = gcd(p[k], row[k])
            a, b = p[k]//h, row[k]//h
            if a != 1:
                row = {j: a*z for j, z in row.items()}
            for j, z in p.items():
                t = row.get(j, 0) - b*z
                if t:
                    row[j] = t
                else:
                    row.pop(j, None)
            if row:
                h = gcd(*row.values())
                if h > 1:
                    row = {j: z//h for j, z in row.items()}
    return len(basis)


def wall_space(a, b, even_first, omit_first, jet, symmetry):
    """Odd at coordinates 2,3,4. Symmetry in 3,4. Walls as in the note."""
    rows = defaultdict(lambda: defaultdict(int))
    count = 0
    for x in compositions(a):
        for y in compositions(b):
            powers = tuple(zip(x, y))
            if any((i+j) % 2 != int(k != 0 or not even_first)
                   for k, (i, j) in enumerate(powers)):
                continue
            if not omit_first and powers[0] == (0, 0):
                continue
            # A difference or a sum on a free orbit, and fixed orbits for +1 only.
            if powers[2] > powers[3] or (symmetry < 0 and powers[2] == powers[3]):
                continue
            swap = powers[:2] + (powers[3], powers[2])
            for p, sign in (((powers, 1), (swap, symmetry)) if swap != powers else ((powers, 1),)):
                for i in range(4):
                    for j in range(i+1, 4):
                        q = list(p)
                        q[i] = p[i][0]+p[j][0], p[i][1]+p[j][1]
                        q[j] = (0, 0)
                        rows[i, j, tuple(q), 0][count] += sign
                        if jet and (i,j) == (0,1):
                            for d in (0,1):
                                if p[j][d]:
                                    powers_d = list(q)
                                    powers_d[i] = (q[i][0]-(d==0), q[i][1]-(d==1))
                                    rows[i, j, tuple(powers_d), d+1][count] += sign*p[j][d]
            count += 1
    matrix = [{k: z for k, z in row.items() if z} for row in rows.values()]
    rank = rational_rank(matrix)
    return count, rank, count-rank


def check(jet, predicted, symmetry=-1):
    blocks = [
        wall_space(8, 7, True, False, jet, symmetry),
        wall_space(7, 7, False, False, jet, symmetry),
        wall_space(8, 6, False, False, jet, symmetry),
        wall_space(7, 6, True, True, jet, symmetry),
    ]
    print('Double order on the (1,2) pair:', jet, 'symmetry:', symmetry, flush=True)
    for key, triple in zip(('target', 'X input', 'Y input', 'intersection'), blocks):
        print(key, triple, flush=True)
    a, b, c, d = (block[-1] for block in blocks)
    assert (a, b, c, d) == predicted
    assert a == b+c-d


def main():
    check(False, (306, 226, 217, 137))
    check(True, (188, 131, 125, 68))
    print('Verified both decompositions over Q.')


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    main()
