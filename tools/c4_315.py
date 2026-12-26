"""Verify vanishing for the 315 of Sp8 using the signed wall description.

Run with Python 3.10 or later, with assertions enabled. See
data/verification/c4/c4_315.md for the two Hilbert series bounds.
Only the standard library is used.
"""
from collections import Counter
from heapq import heappop, heappush
from itertools import combinations
from math import gcd, isqrt

PRIME = 65521
INDEX = range(4)
PAIRS = list(combinations(INDEX, 2))
TRIPLES = list(combinations(INDEX, 3))

# Pack eight exponents in six-bit fields. Computed vectors are homogeneous
# of degree at most 16. LCMs may have larger total degree, but every
# individual exponent of an LCM is still at most 16.
UNIT = 1 << 48
MASK = UNIT - 1
VARIABLES = [1 << (42 - 6*i) for i in range(8)]
HIGH = sum(x << 5 for x in VARIABLES)


def degree(m):
    return sum((m >> i) & 63 for i in range(0, 48, 6))


def lcm(a, b):
    return sum(max((a >> i) & 63, (b >> i) & 63) << i for i in range(0, 48, 6))


def divides(a, b):
    # A borrow in any field sets a high bit.
    return ((b-a) & HIGH) == 0


def add(f, k, v):
    t = f.get(k, 0) + v
    if t:
        f[k] = t
    else:
        f.pop(k, None)


def combine(*parts):
    result = {}
    for c, f in parts:
        for k, v in f.items():
            add(result, k, c*v)
    return result


def difference(a, b):
    return combine((1, a), (-1, b))


def coordinate(i):
    return [{VARIABLES[2*i+r]: 1} for r in range(2)]


def both(i, j):
    # Ideal of the union p_i = p_j and p_i = -p_j.
    x, y = VARIABLES[2*i:2*i+2]
    u, v = VARIABLES[2*j:2*j+2]
    return [{2*x: 1, 2*u: -1}, {x+y: 1, u+v: -1},
            {2*y: 1, 2*v: -1}, {x+v: 1, u+y: -1}]


def columns(equations, n):
    # Lifts of the wall equations into the free module on the walls.
    for i in range(n):
        yield {k*UNIT: row[i] for k, row in enumerate(equations) if i in row}


def sample_basis(rows, cut, n):
    """Find some integral wall tuples by position elimination over Q.

    No spanning assertion is used. Every output tuple is independently
    checked on every wall by direct substitution below.
    """
    G = [{} for _ in range(cut+n)]

    def plus(f, g, shift, c):
        for m, v in g.items():
            add(f, m+shift, c*v)

    def insert(f, start=-1):
        while f:
            x = min(f)
            i, a = divmod(x, UNIT)
            b = next((b for b in G[i] if divides(b, a)), None)
            if b is None:
                break
            g = G[i][b]
            p, q = f[x], g[i*UNIT+b]
            d = gcd(p, q)
            if q != d:
                f = {m: v*(q//d) for m, v in f.items()}
            plus(f, g, a-b, -(p//d))
        if f:
            d = gcd(*f.values())
            if d != 1:
                f = {m: v//d for m, v in f.items()}
            if i == start:
                push(a)
            G[i][a] = f

    for f in rows:
        insert(f)
    for i, g in enumerate(G):
        queue = []

        def push(a):
            for b in g:
                z = lcm(a, b)
                if degree(z) <= 16:
                    heappush(queue, (degree(z), z, a, b))

        old = list(g.items())
        g.clear()
        for a, f in old:
            push(a)
            g[a] = f
        seen = set()
        while queue:
            _, z, a, b = heappop(queue)
            if not any(divides(c, z) and (a, c) in seen and (b, c) in seen for c in g):
                f = {}
                plus(f, g[a], z-a, g[b][i*UNIT+b])
                plus(f, g[b], z-b, -g[a][i*UNIT+a])
                insert(f, i)
            seen.update(((a, b), (b, a)))
        if i < cut:
            g.clear()
        else:
            for a in list(g):
                if any(a != b and divides(b, a) for b in g):
                    del g[a]
    return [{k-cut*UNIT: v for k, v in f.items()} for g in G[cut:] for f in g.values()]


def edge(i, j, parity):
    """Even ordered pairs with symmetry or antisymmetry under reversal."""
    return {PAIRS.index((min(i, j), max(i, j))): 1 if i < j else parity}


def restrict(f, i, j, sign):
    # Substitute p_j = sign * p_i into the tuple f.
    image = [{} for _ in PAIRS]
    for k, v in f.items():
        q, m = divmod(k, UNIT)
        for r in range(2):
            u, w = VARIABLES[2*i+r], VARIABLES[2*j+r]
            exponent = (m//w) & 63
            m += exponent*(u-w)
            v *= sign**exponent
        add(image[q], m, v)
    return image


def even_samples(parity):
    # Successively impose wall conditions on unordered pairs.
    wall = []
    for i, j in PAIRS:
        if parity == -1:
            wall.append((edge(i, j, parity), both(i, j)))
        for k in INDEX:
            if k not in (i, j):
                diff = difference(edge(i, k, parity), edge(j, k, parity))
                wall.append((diff, both(i, j)))
    tuples = [{i*UNIT: 1} for i in range(6)]
    size = 4 if parity == 1 else 6
    for pos in range(0, len(wall), size):
        group = wall[pos:pos+size]
        rows = [{i*UNIT+z: v for z, v in h.items()}
                for i, (_, ideal) in enumerate(group) for h in ideal]
        for f in tuples:
            q = {k+len(group)*UNIT: v for k, v in f.items()}
            for i, (row, _) in enumerate(group):
                for k, v in f.items():
                    a, m = divmod(k, UNIT)
                    if a in row:
                        add(q, i*UNIT+m, row[a]*v)
            rows.append(q)
        tuples = sample_basis(rows, len(group), 6)
    for f in tuples:
        assert len({degree(k) for k in f}) == 1 and degree(min(f)) <= 16
        for i, j in PAIRS:
            transposition = list(INDEX)
            transposition[i], transposition[j] = j, i
            for sign in (-1, 1):
                values = restrict(f, i, j, sign)
                for z, (a, b) in enumerate(PAIRS):
                    target = edge(transposition[a], transposition[b], parity)
                    ((t, c),) = target.items()
                    assert values[z] == {m: c*v for m, v in values[t].items()}
    return tuples


def signed(i, j):
    # The signed tuple has zero sum in each row.
    a, b, _ = [k for k in INDEX if i != k]
    if j == a:
        return {2*i: 1}
    if j == b:
        return {2*i+1: 1}
    return {2*i: -1, 2*i+1: -1}


def apply(tuples, matrix):
    for f in tuples:
        q = {}
        for i, row in enumerate(matrix):
            for k, v in f.items():
                a, m = divmod(k, UNIT)
                if a in row:
                    add(q, i*UNIT+m, v*row[a])
        if q:
            yield q


def multiply(tuples):
    for f in tuples:
        for r in range(2):
            yield {k+VARIABLES[2*((k//UNIT)//2)+r]: v for k, v in f.items()}


def signed_relations():
    # Tripling the row projection avoids fractions.
    for parity in (1, -1):
        matrix = []
        for i in INDEX:
            a, b, c = [edge(i, j, parity) for j in INDEX if i != j]
            matrix.extend([combine((2, a), (-1, b), (-1, c)),
                           combine((-1, a), (2, b), (-1, c))])
        yield from multiply(apply(even_samples(parity), matrix))


def triangle_relations(relations):
    def skew(i, j):
        return difference(signed(i, j), signed(j, i))
    cycles = [combine((1, skew(i, j)), (1, skew(j, k)), (1, skew(k, i)))
              for i, j, k in TRIPLES[:3]]
    return apply(multiply(relations), cycles)


def signed_cokernel():
    equations = []
    rows = []

    def impose(linear, ideal):
        k = len(equations)
        equations.append(linear)
        rows.extend({k*UNIT+z: v for z, v in h.items()} for h in ideal)

    for i in INDEX:
        for t in range(2):
            impose({2*i+t: 1}, coordinate(i))
    for i, j in PAIRS:
        for k in INDEX:
            if k in (i, j):
                continue
            impose(difference(signed(k, i), signed(k, j)), both(i, j))
            a = len(equations)
            equations.extend([signed(i, k), signed(j, k)])
            # Two simultaneous congruences in the sum/difference basis.
            for r in range(2):
                for u, v in [(i, j), (j, i)]:
                    rows.append({a*UNIT+VARIABLES[2*u+r]: 1,
                                 (a+1)*UNIT+VARIABLES[2*v+r]: 1})
    assert len(equations) == 44
    return rows + list(columns(equations, 8))


def triangle_cokernel():
    cycles = [{0: 1}, {1: 1}, {2: 1}, {0: 1, 1: -1, 2: 1}]
    equations = []
    rows = []
    for t, s in zip(TRIPLES, cycles):
        for i, j in combinations(t, 2):
            a = len(equations)
            equations.append(s)
            rows.extend({a*UNIT+z: v for z, v in h.items()} for h in both(i, j))
    assert len(equations) == 12
    return rows + list(columns(equations, 3))


def bound(cols, n):
    """Upper bound on the Hilbert series of the cokernel.

    Homogeneous computations use reverse lex order, breaking ties by
    component. Every vector constructed belongs to the image over F_p.
    Its leading monomial generates part of the initial module. Neither
    a complete Groebner basis nor a guess about good primes is needed.
    """
    G = [{} for _ in range(n)]
    queue = []
    pairs = [set() for _ in range(n)]

    def plus(f, g, shift, c):
        for m, v in g.items():
            k = m+shift
            a = (f.get(k, 0)+c*v) % PRIME
            if a:
                f[k] = a
            else:
                f.pop(k, None)

    def insert(f):
        while f:
            x = min(f)
            i, a = x & 255, x >> 8
            b = next((b for b in G[i] if divides(b, a)), None)
            if b is None:
                break
            plus(f, G[i][b], (a-b) << 8, -f[x])
        if f:
            d = pow(f[x], -1, PRIME)
            f = {k: v*d % PRIME for k, v in f.items()}
            for b in G[i]:
                z = lcm(a, b)
                if degree(z) <= 16:
                    heappush(queue, (degree(z), z, i, a, b))
            G[i][a] = f

    pending = sorted(cols, key=lambda f: (degree(min(f)), len(f)), reverse=True)
    while queue or pending:
        if pending and (not queue or degree(min(pending[-1])) < queue[0][0]):
            f = pending.pop()
            assert len({degree(k) for k in f}) == 1
            assert degree(min(f)) <= 16 and max(f) < n*UNIT
            insert({((k & MASK) << 8)+(k//UNIT): v % PRIME
                    for k, v in f.items() if v % PRIME})
            continue
        _, z, i, a, b = heappop(queue)
        g, seen = G[i], pairs[i]
        if not any(divides(c, z) and (a, c) in seen and (b, c) in seen for c in g):
            f = {}
            plus(f, g[a], (z-a) << 8, 1)
            plus(f, g[b], (z-b) << 8, -1)
            insert(f)
        seen.update(((a, b), (b, a)))

    # Inclusion-exclusion on the LCMs of the minimal monomial generators.
    numerator = Counter()
    for g in G:
        q = {0: 1}
        for a in g:
            if not any(b != a and divides(b, a) for b in g):
                for b, m in list(q.items()):
                    add(q, lcm(a, b), -m)
        for a, m in q.items():
            numerator[degree(a)] += m
    return numerator


def main():
    assert all(PRIME % p for p in range(2, isqrt(PRIME)+1))
    signed_bounds = bound(signed_cokernel(), 44)
    triangle_bounds = bound(triangle_cokernel(), 12)
    relations = list(signed_relations())
    signed_bounds.update(bound(relations, 8))
    triangle_bounds.update(bound(triangle_relations(relations), 3))
    # The sum of the two cokernel upper bounds equals the numerator
    # of the direct sum of the wall targets in each calculation.
    assert signed_bounds == Counter({0: 44, 1: -64, 2: -16, 3: 48, 4: -12})
    assert triangle_bounds == Counter({0: 12, 2: -48, 3: 48, 4: -12})
    print('Sp8 315 verified. Both signed and triangle quotients vanish.')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run with assertions enabled.')
    main()
