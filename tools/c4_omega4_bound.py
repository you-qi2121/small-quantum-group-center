"""Bound generation of the Sp8 omega4 wall numerator by homogeneous syzygies."""
from collections import Counter
from itertools import combinations, product
from math import gcd
from heapq import heappop, heappush

def join(x, y):
    return tuple(max(a, b) for a, b in zip(x, y))

def divides(x, y):
    return all(a <= b for a, b in zip(x, y))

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
    for m in ((0, 1, 2, 3), (0, 2, 1, 3), (0, 3, 1, 2)):
        for e, f in product(quadrics(*m[:2]), quadrics(*m[2:])):
            yield {mono(*e[i],*f[j]): (-1)**(i+j) for i,j in product((0, 1), repeat=2)}


def groebner():
    G = {}
    pairs = []
    def add(f):
        f = reduce_poly(f, G)
        if f:
            a = min(f)
            for b in G:
                v = join(a, b)
                # The coprime case is automatic.
                if sum(v) < sum(a)+sum(b):
                    heappush(pairs, (sum(v), v, a, b))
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
    print('initial degrees',Counter(map(sum, M)),flush=True)
    missing = set()
    for x, y in combinations(M, 2):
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
    print('syzygy degrees',Counter(map(sum, missing)))
    return max(4, max(map(sum, missing)))


if __name__ == '__main__':
    print(bound())
