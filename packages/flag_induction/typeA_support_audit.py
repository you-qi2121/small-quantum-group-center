#!/usr/bin/env python3
"""Exact, complete highest-weight support audit for type-A center bidegrees.

For E_(a+b)^(-2a), use the T-character
  sum_{s=0}^b Sym^s(u) tensor exterior^(b-s)(u) tensor exterior^(a+s)(n).
No BGG differential is computed.  A candidate at cohomological degree a-b
is necessary, never sufficient, for occurrence in the center.

Every regular nu+rho has a unique decreasing rearrangement lambda+rho.
Thus sorting each occurring weight once exhausts all dominant candidates,
without an externally selected list of highest weights.

All character coefficients and dimensions are Python integers.  Packed
weights use an explicitly bounded balanced-radix encoding, not hashing.

Run: python typeA_support_audit.py --n 6 --max-b 3 --output sl6_support_audit.json
"""

import argparse
from collections import Counter
from itertools import combinations, combinations_with_replacement, permutations
import json
from math import comb
from pathlib import Path
from time import monotonic


class TypeACharacters:
    def __init__(self, n, max_b):
        if n < 2 or not 0 <= max_b <= n*(n-1)//2:
            raise ValueError((n, max_b))
        self.n = n
        self.N = n*(n-1)//2
        self.max_b = max_b
        self.base = 1 << (4*self.N + 4*max_b + 1).bit_length()
        self.powers = tuple(self.base**i for i in range(n-1))
        self.root_vectors = []
        for i in range(n):
            for j in range(i+1, n):
                v = [0]*n
                v[i], v[j] = 1, -1
                self.root_vectors.append(tuple(v))
        self.roots = [self.pack(v) for v in self.root_vectors]
        self.rho2 = tuple(n-1-2*i for i in range(n))
        self.ext = [Counter() for _ in range(self.N+1)]
        self.ext[0][0] = 1
        for done, r in enumerate(self.roots):
            for k in range(done, -1, -1):
                for wt, multiplicity in self.ext[k].items():
                    self.ext[k+1][wt+r] += multiplicity
        self.sym = [Counter() for _ in range(max_b+1)]
        self.sym[0][0] = 1
        for r in self.roots:
            for k in range(1, max_b+1):
                for wt, multiplicity in self.sym[k-1].items():
                    self.sym[k][wt+r] += multiplicity
        assert all(sum(c.values()) == comb(self.N, k)
                   for k, c in enumerate(self.ext))
        assert all(sum(c.values()) == comb(self.N+k-1, k)
                   for k, c in enumerate(self.sym))
        self.negative_ext = [Counter({-w:c for w,c in e.items()}) for e in self.ext]
        self.pair = {}

    def pack(self, v):
        assert len(v) == self.n and sum(v) == 0
        assert all(abs(x) < self.base//2 for x in v)
        return sum(v[i]*self.powers[i] for i in range(self.n-1))

    def unpack(self, value):
        v = []
        for i in range(self.n-1):
            digit = (value+self.base//2) % self.base - self.base//2
            v.append(digit)
            value = (value-digit)//self.base
        assert value == 0
        v.append(-sum(v))
        assert all(abs(x) < self.base//2 for x in v)
        return tuple(v)

    @staticmethod
    def convolution(A, B):
        C = Counter()
        for x, cx in A.items():
            for y, cy in B.items():
                C[x+y] += cx*cy
        return C

    def character(self, a, b):
        if not 0 <= b <= self.max_b:
            raise ValueError(b)
        C = Counter()
        expected_dim = 0
        for s in range(b+1):
            if a+s > self.N:
                continue
            key = (b, s)
            if key not in self.pair:
                self.pair[key] = self.convolution(self.sym[s], self.ext[b-s])
            C.update(self.convolution(self.pair[key], self.negative_ext[a+s]))
            expected_dim += comb(self.N+s-1, s)*comb(self.N, b-s)*comb(self.N, a+s)
        assert sum(C.values()) == expected_dim
        return C

    def dominant_inverse(self, nu):
        shifted2 = tuple(2*nu[i]+self.rho2[i] for i in range(self.n))
        if len(set(shifted2)) != self.n:
            return None
        # This permutation sends sorted positions to positions of nu+rho.
        p = tuple(sorted(range(self.n), key=lambda i:shifted2[i], reverse=True))
        degree = sum(p[i] > p[j] for i in range(self.n) for j in range(i+1,self.n))
        highest2 = tuple(shifted2[p[i]]-self.rho2[i] for i in range(self.n))
        assert all(x % 2 == 0 for x in highest2)
        highest = tuple(x//2 for x in highest2)
        assert all(highest[i] >= highest[i+1] for i in range(self.n-1))
        return highest, degree

    def audit(self, a, b):
        C = self.character(a, b)
        chains = {}
        singular_count = 0
        for packed, multiplicity in C.items():
            result = self.dominant_inverse(self.unpack(packed))
            if result is None:
                singular_count += 1
                continue
            highest, degree = result
            if highest not in chains:
                chains[highest] = [0]*(self.N+1)
            chains[highest][degree] += multiplicity
        records = []
        for highest in sorted(chains, reverse=True):
            dims = chains[highest]
            if not dims[a-b]:
                continue
            records.append({
                'highest_weight_e':list(highest),
                'dynkin_labels':[highest[i]-highest[i+1] for i in range(self.n-1)],
                'target_chain_dimension':dims[a-b],
                'chain_dimensions':{str(i):d for i,d in enumerate(dims) if d},
                'euler_characteristic':sum((-1)**i*d for i,d in enumerate(dims)),
            })
        return {
            'a':a, 'b':b, 'target_cohomological_degree':a-b,
            'total_module_dimension':sum(C.values()),
            'distinct_module_weights':len(C),
            'rho_singular_weights':singular_count,
            'candidates':records,
        }


def brute_force_controls():
    """Compare packed characters and sorting inversion against naive A1/A2."""
    for n in (2,3):
        N = n*(n-1)//2
        model = TypeACharacters(n, min(2,N))
        roots = model.root_vectors
        zero = (0,)*n
        def weight(indices):
            return tuple(sum(roots[k][i] for k in indices) for i in range(n))
        for b in range(min(2,N)+1):
            for a in range(b, N+1):
                naive = Counter()
                for s in range(b+1):
                    if a+s > N:
                        continue
                    for I in combinations_with_replacement(range(N),s):
                        x = weight(I)
                        for J in combinations(range(N),b-s):
                            y = weight(J)
                            for K in combinations(range(N),a+s):
                                z = weight(K)
                                naive[tuple(x[i]+y[i]-z[i] for i in range(n))] += 1
                packed = model.character(a,b)
                assert naive == Counter({model.unpack(w):c for w,c in packed.items()})
                for nu in naive:
                    # Enumerate all Weyl elements and retain dominant inverse.
                    shifted = tuple(2*nu[i]+model.rho2[i] for i in range(n))
                    matches = []
                    for p in permutations(range(n)):
                        lam2 = tuple(shifted[p[i]]-model.rho2[i] for i in range(n))
                        if all(lam2[i] >= lam2[i+1] for i in range(n-1)):
                            degree = sum(p[i]>p[j] for i in range(n) for j in range(i+1,n))
                            assert all(x % 2 == 0 for x in lam2)
                            matches.append((tuple(x//2 for x in lam2),degree))
                    inverse = model.dominant_inverse(nu)
                    assert matches == ([] if inverse is None else [inverse])
    return 'passed: all A1/A2 characters with b<=2, and every Weyl inverse'


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--n', type=int, default=6)
    parser.add_argument('--max-b', type=int, default=3)
    parser.add_argument('--output', type=Path, default=Path('sl6_support_audit.json'))
    args = parser.parse_args()
    started = monotonic()
    controls = brute_force_controls()
    print(controls, flush=True)
    model = TypeACharacters(args.n, args.max_b)
    output = {
        'n':args.n, 'positive_root_count':model.N,
        'arithmetic':'exact Python integers; no finite-field specialization',
        'criterion':'necessary support test only; does not compute cohomology',
        'character_formula':'sum_s Sym^s(u) x exterior^(b-s)(u) x exterior^(a+s)(n)',
        'controls':controls, 'rows':[],
    }
    for b in range(1,args.max_b+1):
        for a in range(b+1,model.N-b+1):
            row = model.audit(a,b)
            output['rows'].append(row)
            output['elapsed_seconds'] = monotonic()-started
            args.output.write_text(json.dumps(output,indent=2)+'\n')
            print('n=%d a=%d b=%d i=%d candidates=%s time=%.2fs' % (
                args.n,a,b,a-b,
                [(c['dynkin_labels'],c['target_chain_dimension']) for c in row['candidates']],
                output['elapsed_seconds']),flush=True)
    print('Saved',str(args.output),flush=True)


if __name__ == '__main__':
    main()
