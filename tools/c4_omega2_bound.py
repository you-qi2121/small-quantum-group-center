"""Bound generation of the Sp8 omega2 wall numerator by homogeneous syzygies."""
from collections import Counter
from itertools import combinations
from math import gcd
from heapq import heappop, heappush

def degree(m):
    return sum(m[:-1])


def join(x, y):
    assert x[-1] == y[-1]
    return tuple(max(a, b) for a, b in zip(x, y))

def divides(x, y):
    return x[-1] == y[-1] and all(a <= b for a, b in zip(x, y))

def shift(x, a, b):
    return tuple(k+i-j for k, i, j in zip(x, a, b))

def extend(f, g, a, b, c):
    for x, n in g.items():
        v = shift(x, a, b)
        f[v] = f.get(v, 0)+c*n
        if not f[v]:
            del f[v]


def reduce_poly(f, G):
    # All terms have the same total degree. Use degrevlex, so the first
    # lexicographic exponent in reversed variable order leads.
    while f:
        a = min(f)
        j = next((b for b in G if divides(b, a)), None)
        if j is None:
            break
        p, q = G[j][j], f[a]
        if p != 1:
            f = {x: p*n for x,n in f.items()}
        extend(f, G[j], a, j, -q)
    if f:
        h = gcd(*f.values())
        if f[min(f)] < 0:
            h = -h
        f = {x: n//h for x,n in f.items()}
    return f


def equations():
    # Eliminate repeated notation by identifying a variable with its index.
    def mono(*indices):
        return tuple(indices.count(i) for i in range(8))
    def quadrics(i, j):
        x, y, u, v = 2*i, 2*i+1, 2*j, 2*j+1
        return [((x, x), (u, u)), ((y, y), (v, v)),
                ((x, y), (u, v)), ((x, v), (u, y))]
    # The last index labels a component of a free module of rank three.
    # The component for (a,b) with a < b < 3 is g_ab + g_b3 - g_a3.
    triangles = list(combinations(range(3), 2))
    for i, j in combinations(range(4), 2):
        for pos, neg in quadrics(i, j):
            f = {}
            for c, (a, b) in enumerate(triangles):
                sign = int((i, j) == (a, b))
                if j == 3:
                    sign = int(i == b)-int(i == a)
                if sign:
                    f[mono(*pos)+(c,)] = sign
                    f[mono(*neg)+(c,)] = -sign
            yield f


def groebner():
    G = {}
    pairs = []
    def add(f):
        f = reduce_poly(f, G)
        if f:
            a = min(f)
            for b in G:
                # Include every pair in the same component, even for
                # relatively prime leading monomials.
                if a[-1] == b[-1]:
                    v = join(a, b)
                    heappush(pairs, (degree(v), v, a, b))
            G[a] = f
    for f in equations():
        add(f)
    while pairs:
        _, m, x, y = heappop(pairs)
        f = {}
        extend(f, G[x], m, x, G[y][y])
        extend(f, G[y], m, y, -G[x][x])
        add(f)
    return [x for x in G if not any(y != x and divides(y, x) for y in G)]


def bound():
    M = groebner()
    print('initial degrees',Counter(map(degree, M)),flush=True)
    missing = set()
    for x, y in combinations(M, 2):
        if x[-1] != y[-1]:
            continue
        a = join(x, y)
        if a in missing:
            continue
        # Check that x and y are connected by pairs of strictly smaller LCM.
        marked = {x}
        stack = [x]
        candidates = [v for v in M if divides(v, a)]
        while stack and y not in marked:
            u = stack.pop()
            for v in candidates:
                if v not in marked and join(u, v) != a:
                    marked.add(v)
                    stack.append(v)
        if y not in marked:
            missing.add(a)
    print('syzygy degrees',Counter(map(degree, missing)))
    return max(2, max(map(degree, missing)))


if __name__ == '__main__':
    print(bound())
