"""Prove S = x A + y A in the signed four-row arrangement over Q.

See data/verification/c4/adjoint.md for the application to Sp8.
"""
from collections import Counter
from heapq import heappop, heappush
from math import gcd

N = 4
ZERO = (0,) * (2*N)


def variable(k):
    e = list(ZERO)
    e[k] = 1
    return tuple(e)


def lcm(a, b):
    return tuple(map(max, a, b))


def divides(a, b):
    return all(x <= y for x, y in zip(a, b))


def shift(a, b, c):
    """Exponents of a*b/c, where c divides b."""
    return tuple(x+y-z for x, y, z in zip(a, b, c))


# Keys are (component, exponent). The leading term is min(row).
# All terms are homogeneous, so an exponent comparison suffices
# for the graded reverse lex order in each position.
def add_multiple(f, g, scalar, numerator, denominator):
    for (i, a), n in g.items():
        k = i, shift(a, numerator, denominator)
        t = f.get(k, 0) + n*scalar
        if t:
            f[k] = t
        else:
            f.pop(k, None)


def reduce_lead(f, basis):
    """Cancel divisible leading terms, clearing denominators over Q."""
    f = f.copy()
    while f:
        i, a = min(f)
        b = next((v for v in basis[i] if divides(v, a)), None)
        if b is None:
            break
        g = basis[i][b]
        x, y = f[i, a], g[i, b]
        h = gcd(x, y)
        x, y = x//h, y//h
        if y != 1:
            f = {k: r*y for k, r in f.items()}
        add_multiple(f, g, -x, a, b)
    h = gcd(*f.values())
    return {k: r//h for k, r in f.items()} if h > 1 else f


def graph(tangent):
    """First positions enforce the walls. The last four record the tuple."""
    columns = [{} for _ in range(N)]
    equations = []
    for i in range(N):
        if tangent:
            columns[i][len(equations), ZERO] = 1
            equations.append({i: 1})
        for j in range(i):
            for s in (1, -1):
                columns[i][len(equations), ZERO] = 1
                columns[j][len(equations), ZERO] = -s if tangent else -1
                equations.append({i: 1, j: -s})
    for i in range(N):
        columns[i][len(equations)+i, ZERO] = 1
    for k, row in enumerate(equations):
        for axis in (0, 1):
            columns.append({(k, variable(2*i+axis)): v for i, v in row.items()})
    return columns, len(equations)


def groebner(rows, eliminate=0):
    """Buchberger over Q with the chain criterion and position elimination."""
    basis = [{} for _ in range(eliminate+N)]
    pairs = [[] for _ in basis]

    def insert(row):
        f = reduce_lead(row, basis)
        if not f:
            return
        i, a = min(f)
        for b in basis[i]:
            z = lcm(a, b)
            heappush(pairs[i], (sum(z), z, a, b))
        basis[i][a] = f

    for row in rows:
        insert(row)
    # A pair in position i can only add rows led in i or a later
    # position. This lets us finish the positions in ascending order.
    for i, g in enumerate(basis):
        seen = set()
        while pairs[i]:
            _, z, a, b = heappop(pairs[i])
            skip = any((a, c) in seen and (b, c) in seen and divides(c, z)
                       for c in g)
            if not skip:
                f = {}
                add_multiple(f, g[a], g[b][i, b], z, a)
                add_multiple(f, g[b], -g[a][i, a], z, b)
                insert(f)
            seen.add((a, b))
            seen.add((b, a))

    # Keep one vector per minimal leader in the final N positions.
    result = [{} for _ in range(N)]
    for i, g in enumerate(basis[eliminate:]):
        for a, f in g.items():
            if not any(b != a and divides(b, a) for b in g):
                assert all(k >= eliminate for k, m in f)
                result[i][a] = {(k-eliminate, m): v for (k, m), v in f.items()}
    return result


def vectors(basis):
    return [f for g in basis for f in g.values()]


def main():
    A = groebner(*graph(False))
    S = groebner(*graph(True))
    rows = []
    for f in vectors(A):
        for axis in (0, 1):
            rows.append({(i, shift(m, variable(2*i+axis), ZERO)): v
                         for (i, m), v in f.items()})
    R = groebner(rows)
    for label, basis in [('A', A), ('S', S), ('xA+yA', R)]:
        sizes = Counter(sum(m) for g in basis for m in g)
        print(label, 'leading monomials by degree', dict(sorted(sizes.items())))
    assert len(vectors(S)) == 79
    for f in vectors(S):
        if reduce_lead(f, R):
            raise AssertionError('A tangent generator did not reduce to zero')
    print('All', len(vectors(S)), 'tangent generators reduce to zero.')


if __name__ == '__main__':
    main()
