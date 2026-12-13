"""Reproducible rational BGG operators and deterministic diamond signs.

The source conventions are those of typeA_bgg_maps.py.  This driver checks
each PBW division, checkpoints every derived map, and verifies every complete
Bruhat square over Q.  No modular identity is used to construct the maps.
"""
import argparse
from collections import Counter
import json
from pathlib import Path
import time
import sympy as sp
from typeA_bgg_maps import TypeABGGMaps


def pack_edge(e):
    return [list(e[0]), list(e[1])]


def pack_poly(p):
    return [[list(w), str(c)] for w, c in sorted(p.items())]


def load_maps(path):
    out = {}
    if Path(path).exists():
        for line in Path(path).read_text().splitlines():
            if not line.strip():
                continue
            d = json.loads(line)
            out[tuple(map(tuple, d['edge']))] = {
                tuple(w): sp.Rational(c) for w, c in d['poly']}
    return out


class CertifiedMaps(TypeABGGMaps):
    def solve_division(self, known, rhs, deg, side):
        assert known and rhs, 'division by zero or zero edge'
        out = super().solve_division(known, rhs, deg, side)
        got = self.mul(known, out) if side == 'left' else self.mul(out, known)
        assert got == rhs, ('failed exact PBW division', deg, side)
        assert out
        # Since U(n) is a domain, the checked solution of multiplication by
        # the nonzero known polynomial is unique.
        return out


def deterministic_signs(B):
    """Solve the complete diamond sign system over F_2 using integer bitsets."""
    idx = {e: i for i, e in enumerate(B.edges)}
    ne = len(idx)
    rhsbit = 1 << ne
    mask = rhsbit - 1
    pivots = {}
    for s, t1, u, t2 in B.diamonds:
        row = rhsbit
        for e in [(s,t1),(t1,u),(s,t2),(t2,u)]:
            row ^= 1 << idx[e]
        while row & mask:
            pivot = ((row & mask) & -(row & mask)).bit_length()-1
            if pivot in pivots:
                row ^= pivots[pivot]
            else:
                pivots[pivot] = row
                break
        else:
            assert not (row & rhsbit), 'inconsistent diamond sign equations'
    solution = 0
    for pivot, row in sorted(pivots.items(), reverse=True):
        bit = bool(row & rhsbit) ^ bool((row & solution).bit_count() % 2)
        if bit:
            solution |= 1 << pivot
    signs = {e: -1 if (solution >> i) & 1 else 1 for e,i in idx.items()}
    for s,t1,u,t2 in B.diamonds:
        assert signs[s,t1]*signs[t1,u] == -signs[s,t2]*signs[t2,u]
    return signs, {'equations': len(B.diamonds), 'rank': len(pivots),
                   'variables': ne, 'free': ne-len(pivots)}


def build(n, minimum, path):
    B = CertifiedMaps(n, (1,)+(0,)*(n-2)+(-1,))
    previous = load_maps(path)
    assert all(e in B.edges for e in previous)
    B.maps.update(previous)
    known = set(previous)
    start = time.time()
    with open(path, 'a', buffering=1) as stream:
        def save_new():
            for e, poly in B.maps.items():
                if e not in known:
                    stream.write(json.dumps({'edge': pack_edge(e),
                                             'poly': pack_poly(poly)})+'\n')
                    known.add(e)
        save_new()
        for round_no in range(100):
            before = len(B.maps)
            # One exact solve at a time; mirror the established square solver.
            for s,t1,u,t2 in B.diamonds:
                es = [(s,t1),(t1,u),(s,t2),(t2,u)]
                present = [e in B.maps for e in es]
                if sum(present) != 3:
                    continue
                k = present.index(False)
                e = es[k]
                if B.length[e[1]] < minimum:
                    continue
                m0,m1,m2,m3 = [B.maps.get(x) for x in es]
                if k == 0: knownp,rhs,side=m1,B.mul(m3,m2),'left'
                elif k == 1: knownp,rhs,side=m0,B.mul(m3,m2),'right'
                elif k == 2: knownp,rhs,side=m3,B.mul(m1,m0),'left'
                else: knownp,rhs,side=m2,B.mul(m1,m0),'right'
                B.maps[e] = B.solve_division(knownp,rhs,B.diffdeg(e),side)
                stream.write(json.dumps({'edge':pack_edge(e),
                                         'poly':pack_poly(B.maps[e])})+'\n')
                known.add(e)
                if len(B.maps) % 100 == 0:
                    print('maps',len(B.maps),'seconds',round(time.time()-start,1),flush=True)
            print('round',round_no,'maps',len(B.maps),'new',len(B.maps)-before,flush=True)
            if len(B.maps) == before:
                break
    counts = {str(q): {'available':sum(B.length[e[1]]==q for e in B.maps),
                      'total':sum(B.length[e[1]]==q for e in B.edges)}
              for q in range(1,n*(n-1)//2+1)}
    for q in range(minimum,n*(n-1)//2+1):
        assert counts[str(q)]['available']==counts[str(q)]['total'], ('missing',q)
    checked = 0
    for d in B.diamonds:
        s,t1,u,t2 = d
        es = [(s,t1),(t1,u),(s,t2),(t2,u)]
        if all(e in B.maps for e in es):
            assert B.mul(B.maps[es[1]],B.maps[es[0]]) == B.mul(B.maps[es[3]],B.maps[es[2]]), ('square',d)
            checked += 1
    signs, sign_info = deterministic_signs(B)
    signpath=Path(path).with_suffix('.signs.json')
    signpath.write_text(json.dumps([{'edge':pack_edge(e),'sign':s}
                                    for e,s in signs.items()]))
    info={'n':n,'highest_weight':list(B.lam),'minimum_target_length':minimum,
          'maps':len(B.maps),'complete_rational_squares_checked':checked,
          'counts_by_target_length':counts,'sign_system':sign_info,
          'seconds':round(time.time()-start,3),
          'max_denominator':max(int(c.q) for p in B.maps.values() for c in p.values())}
    Path(path).with_suffix('.certificate.json').write_text(json.dumps(info,indent=2)+'\n')
    print(json.dumps(info,indent=2),flush=True)


if __name__ == '__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--n',type=int,default=6)
    ap.add_argument('--minimum-target-length',type=int,default=5)
    ap.add_argument('--cache',default='sl6_adjoint_bgg_maps.jsonl')
    args=ap.parse_args()
    build(args.n,args.minimum_target_length,args.cache)
