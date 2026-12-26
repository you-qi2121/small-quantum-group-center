"""Verify vanishing of L(2 omega_2) in type C4. See c4_308.md."""
from collections import Counter
from math import isqrt
from c4_315 import (PRIME, INDEX, PAIRS, UNIT, VARIABLES, add, both, bound,
                    columns, coordinate, difference, even_samples)


def part(i, j, second=False):
    return {PAIRS.index((min(i, j), max(i, j))) + 6*int(second): 1}


def wall_cokernel():
    rows, equations = [], []

    def impose(linear, ideal):
        k = len(equations)
        equations.append(linear)
        rows.extend({k*UNIT+z: v for z, v in h.items()} for h in ideal)

    # The second array is odd at both marked indices.
    for i, j in PAIRS:
        impose(part(i, j, True), coordinate(i))
        impose(part(i, j, True), coordinate(j))
    for i, j in PAIRS:
        for k in INDEX:
            if k in (i, j):
                continue
            impose(difference(part(i, k), part(j, k)), both(i, j))
            a = len(equations)
            equations.extend([part(i, k, True), part(j, k, True)])
            for r in range(2):
                for u, v in [(i, j), (j, i)]:
                    rows.append({a*UNIT+VARIABLES[2*u+r]: 1,
                                 (a+1)*UNIT+VARIABLES[2*v+r]: 1})

        # The two square-ideal congruences in sum/difference coordinates.
        a = len(equations)
        equations.extend([part(i, j), part(i, j, True)])
        for r, s in [(0, 0), (0, 1), (1, 1)]:
            for v in (0, 1):
                h = {}
                for u, w in [(i, i), (j, j), (i, j), (j, i)]:
                    d = int(u != w)
                    key = (a+(v ^ d))*UNIT+VARIABLES[2*u+r]+VARIABLES[2*w+s]
                    add(h, key, 1 if not d else -1)
                rows.append(h)
    assert len(equations) == 60
    return rows + list(columns(equations, 12))


def relations():
    for parity in (1, -1):
        tuples = even_samples(parity)
        for r, s in [(0, 0), (0, 1), (1, 1)]:
            for f in tuples:
                h = {}
                for k, m in f.items():
                    i, j = PAIRS[k//UNIT]
                    add(h, k+VARIABLES[2*i+r]+VARIABLES[2*i+s], m)
                    add(h, k+VARIABLES[2*j+r]+VARIABLES[2*j+s], parity*m)
                    if parity == 1:
                        add(h, k+6*UNIT+VARIABLES[2*i+r]+VARIABLES[2*j+s], -m)
                        add(h, k+6*UNIT+VARIABLES[2*j+r]+VARIABLES[2*i+s], -m)
                if h:
                    yield h
        if parity == -1:
            for f in tuples:
                h = {}
                for k, m in f.items():
                    i, j = PAIRS[k//UNIT]
                    add(h, k+6*UNIT+VARIABLES[2*i]+VARIABLES[2*j+1], m)
                    add(h, k+6*UNIT+VARIABLES[2*j]+VARIABLES[2*i+1], -m)
                if h:
                    yield h


def main():
    assert all(PRIME % p for p in range(2, isqrt(PRIME)+1))
    numerator = bound(wall_cokernel(), 60)
    numerator.update(bound(relations(), 12))
    assert numerator == Counter({0: 60, 1: -72, 2: -48, 3: 72, 4: -12}), numerator
    print('Sp8 308 verified. The paired root quotient vanishes.')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run with assertions enabled.')
    main()
