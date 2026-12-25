"""C4 root datum and integral Sp8 polyvector coefficients for the principal block.

The root matrices act on a symplectic basis e_1,...,e_4,f_1,...,f_4.
Root weights in the coefficient character are Euclidean. Highest weights
in the BGG interface are in simple-root coordinates with alpha_4 long.
"""
from collections import Counter, defaultdict
from functools import cache
from itertools import permutations, product
from math import comb, prod
import sys

from orthogonal_coefficients import coefficients

N = 16
ZERO = (0, 0, 0, 0)
RHO2 = (8, 6, 4, 2)
RHO = (4, 3, 2, 1)
LITTLE = (1, 2, 2, 1)
FOURTH = (1, 2, 3, 2)


def simple(x):
    a, b, c, d = x
    assert (a+b+c+d) % 2 == 0
    return a, a+b, a+b+c, (a+b+c+d)//2


def euclidean(w):
    a, b, c, d = w
    return a, b-a, c-b, 2*d-c


def negative(x):
    return tuple(-v for v in x)


def add(x, y):
    return tuple(a+b for a,b in zip(x, y))


def reflect(i, x):
    y = list(x)
    if i == 3:
        y[i] *= -1
    else:
        y[i], y[i+1] = y[i+1], y[i]
    return tuple(y)


def act(w, x):
    p, signs = w
    return tuple(x[i]*s for i,s in zip(p, signs))


@cache
def roots():
    result = [tuple(2*int(k == i) for k in range(4)) for i in range(4)]
    result += [tuple(int(k == i)+s*int(k == j) for k in range(4))
               for i in range(4) for j in range(i+1,4) for s in (-1,1)]
    assert len(set(result)) == N and tuple(map(sum, zip(*result))) == RHO2
    return tuple(sorted(result))


@cache
def signed_weyl():
    pos = set(roots())
    group = [(w, sum(act(w,r) not in pos for r in pos))
             for w in product(permutations(range(4)), product((-1,1), repeat=4))]
    assert Counter(l for w,l in group) == Counter(map(sum, product(range(2),range(4),range(6),range(8))))
    return group


@cache
def dimension(weight):
    x = euclidean(weight)
    assert x[0] >= x[1] >= x[2] >= x[3] >= 0
    def numerator(v):
        return prod(v)*prod(a*a-b*b for i,a in enumerate(v) for b in v[i+1:])
    q, r = divmod(numerator(add(x,RHO)), numerator(RHO))
    assert r == 0
    return q


def root_matrix(x):
    support = [i for i,v in enumerate(x) if v]
    if len(support) == 1:
        i, = support
        assert x[i] == 2
        return {(i,i+4):1}
    i,j = support
    if x[j] == -1:
        return {(i,j):1, (j+4,i+4):-1}
    return {(i,j+4):1, (j,i+4):1}


@cache
def module():
    pos = roots()
    matrices = list(map(root_matrix, pos))
    matrices += [{(j,i):c for (i,j),c in m.items()} for m in matrices]
    matrices += [{(i,i):1, (i+4,i+4):-1} for i in range(4)]
    weights = pos + tuple(map(negative,pos)) + (ZERO,)*4
    d = coefficients(sys.modules[__name__], pos, matrices, weights)
    # Check the full bracket table and stability of the negative nilradical.
    for f,g in product(range(len(weights)), repeat=2):
        terms = d.lie(f,g)
        if f >= N and N <= g < 2*N:
            assert all(N <= k < 2*N for k,c in terms)
    return d


@cache
def dominant(x):
    y = add(x,RHO)
    length = 0
    while True:
        a,b,c,d = y
        labels = (a-b,b-c,c-d,d)
        if 0 in labels:
            return None,None
        if min(labels) > 0:
            return simple(add(y,negative(RHO))),length
        y = reflect(labels.index(min(labels)), y)
        length += 1


def chain_dimensions(ch,row,col,weight):
    x = add(euclidean(weight),RHO)
    dims = [0,0,0]
    for w,l in signed_weyl():
        k = l-row+col+1
        if 0 <= k < 3:
            dims[k] += ch[add(act(w,x),negative(RHO))]
    return dims


# Pack Euclidean coordinates in balanced base 64. Each absolute coordinate
# is at most 8+2*col <= 24 for all cases through the Lefschetz midpoint.
def pack(x):
    a,b,c,d = x
    return a+64*(b+64*(c+64*d))


def unpack(z):
    coords = []
    for _ in range(4):
        x = (z+32)%64-32
        assert abs(x) <= 24
        coords.append(x)
        z = (z-x)//64
    assert z == 0
    return tuple(coords)


@cache
def powers(limit, exterior):
    out = [Counter() for _ in range(limit+1)]
    out[0][0] = 1
    for r in map(pack, roots()):
        for k in (range(limit,0,-1) if exterior else range(1,limit+1)):
            for x,a in out[k-1].items():
                out[k][x+r] += a
    return out


@cache
def horizontal(col,h):
    result = defaultdict(int)
    for x,m in powers(col,False)[col-h].items():
        for y,n in powers(N,True)[h].items():
            result[x+y] += m*n
    return result


def character(row,col):
    assert 0 <= col <= row and row+col <= N
    result = defaultdict(int)
    ext = powers(N,True)
    for h in range(col+1):
        for x,m in horizontal(col,h).items():
            for y,n in ext[row+col-h].items():
                result[x-y] += m*n
    assert sum(result.values()) == sum(
        comb(N+col-h-1,col-h)*comb(N,h)*comb(N,row+col-h) for h in range(col+1))
    return Counter({unpack(z):m for z,m in result.items()})


def verify_relations():
    d = module()
    assert dimension(LITTLE) == 27 and dimension(FOURTH) == 42
    for t in d.basis(1,1,ZERO):
        for f,g in product(d.SIMPLES, repeat=2):
            diff = Counter(d.apply(f, d.apply(g, {t:1})))
            diff.subtract(d.apply(g, d.apply(f, {t:1})))
            for h,c in d.lie(f,g):
                diff.subtract(d.apply(h, {t:c}))
            assert not any(diff.values())


if __name__ == '__main__':
    verify_relations()
    print('C4 coefficient checks passed.')
