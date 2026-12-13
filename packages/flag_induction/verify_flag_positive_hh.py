#!/usr/bin/env python3
"""Reproduce positive-Hochschild flag-induction obligations in an independent model.

The flag note uses H^(r+s-h)(F_(r,s)). Serre duality identifies its dual
with the established E_(a+b)^(-2a) model, a=N-r, b=s, in degree q=a-b+h.
Unlike center-only drivers, this program computes BOTH adjacent matrices.
It never uses exactness of negative Hochschild degrees to infer a rank.

Run from the project directory: python verify_flag_positive_hh.py --n 4
or --n 5. Matrices, modular rank witnesses, and full input hashes are saved.
"""
import argparse
from collections import defaultdict
import hashlib
from itertools import combinations, combinations_with_replacement
import json
from pathlib import Path
from time import monotonic

import numpy as np
import sympy as sp

from typeA_bgg_maps import TypeABGGMaps
from typeA_bgg_certificate import load_maps, deterministic_signs
from typeA_normal_form import NormalFormE, add_weight
from typeA_streaming_normal_form import StreamingNormalFormE
from typeA_support_audit import TypeACharacters
from verify_sl6_adjoint_b2 import evaluate_operator, modular_rank, matrix_digest


# n, r, s, F previous/middle/next dimensions, F incoming/outgoing ranks.
NOTE_ROWS = {
    4: [(3,3,(6,3,0),(3,0)), (3,4,(26,4,0),(4,0))],
    5: [(3,4,(12,8,0),(8,0)), (3,5,(76,26,4),(22,4)),
        (3,6,(180,58,5),(53,5)), (3,7,(272,59,4),(55,4)),
        (3,8,(239,44,4),(40,4)), (4,4,(141,60,10),(50,10)),
        (4,5,(574,212,24),(188,24)), (4,6,(1326,344,36),(309,35)),
        (4,7,(1705,366,40),(326,40)), (5,5,(2189,580,66),(518,62)),
        (5,6,(4251,950,112),(838,112))],
}


class DegreeBoundedNormalFormE(StreamingNormalFormE):
    """Same ordered integral basis/action, omitting identically empty summands.

The original constructor enumerates Sym^t(u) tensor exterior^(b-t)(u)
even when exterior^(a+t)(n)=0. We skip those terms; the basis ordering of
every nonzero weight space is unchanged. All action formulas are inherited.
"""
    def __init__(self,n,a,b,p=None):
        super().__init__(n,a,0,p,max_cached_basis=1000000,
                         max_weight_spaces=512,max_cached_actions=100000)
        self.b=b
        self.j=a+b
        N=n*(n-1)//2
        self._ug={t:{} for t in range(b+1)}
        for t in range(max(0,b-N),min(b,N-a)+1):
            pairs=defaultdict(list)
            for U in combinations_with_replacement(range(N),t):
                wu=self.word_weight(U,self.u_w)
                for G in combinations(range(N),b-t):
                    wg=self.word_weight(G,self.u_w)
                    pairs[add_weight(wu,wg)].append((U,G))
            self._ug[t]=dict(pairs)


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def verify_case(n,r,s,highest,cache,audit_path,prime=1000003,hh_degree=2,
                output=None,expected=None):
    started=monotonic()
    N=n*(n-1)//2
    a,b=N-r,s
    q=a-b+hh_degree
    assert 0 <= a <= N and 0 <= q <= N and b>=0
    cache,audit_path=Path(cache),Path(audit_path)
    audit=json.loads(audit_path.read_text())
    assert audit['passed'] and audit['n']==n
    assert tuple(audit.get('lambda_e_coordinates',audit.get('highest_weight')))==tuple(highest)
    assert audit['operator_cache_sha256']==sha(cache)
    B=TypeABGGMaps(n,highest)
    maps=load_maps(cache)
    assert len(maps)==len(B.edges)==audit['available_maps']
    assert audit.get('missing_edges_entire_graph',0)==0
    signs,sign_info=deterministic_signs(B)
    E=DegreeBoundedNormalFormE(n,a,b,prime)
    characters=TypeACharacters(n,min(b,N))
    char=characters.character(a,b)
    dimensions={w:char.get(characters.pack(B.dotwt[w]),0) for w in B.verts}
    totals={j:sum(dimensions[w] for w in B.bylen[j]) for j in range(N+1)}
    needed=range(max(q-1,0),min(q+1,N)+1)
    vertices={j:[w for w in B.bylen[j] if dimensions[w]] for j in needed}
    offsets={}
    for j in needed:
        offsets[j]={}
        off=0
        for w in vertices[j]:
            offsets[j][w]=off
            assert E.space(B.dotwt[w]).dim==dimensions[w]
            off+=dimensions[w]
        assert off==totals[j]
    print('positive-HH case',n,r,s,'a,b,q',a,b,q,'dimensions',
          [totals.get(j,0) for j in (q-1,q,q+1)],flush=True)
    records,matrices={},{}
    used_edges=set()
    for j in (q-1,q):
        if j<0:
            D=np.zeros((totals[q],0),dtype=np.int64)
        elif j>=N:
            D=np.zeros((0,totals[q]),dtype=np.int64)
        else:
            D=np.zeros((totals[j+1],totals[j]),dtype=np.int64)
            for w in vertices[j]:
                mu=B.dotwt[w]
                for v in B.covers[w]:
                    if v not in offsets[j+1]:continue
                    edge=(w,v)
                    poly=maps[edge]
                    delta=tuple(B.dotwt[v][t]-mu[t] for t in range(n))
                    for word,c in poly.items():
                        weight=[0]*n
                        for z in word:
                            aa,bb=B.S.roots[z]
                            weight[aa]+=1;weight[bb]-=1
                        assert tuple(weight)==delta
                        assert int(c.q)%prime
                    used_edges.add(edge)
                    columns=evaluate_operator(E,mu,poly,B.S,prime)
                    for col,entries in enumerate(columns):
                        for row,value in entries.items():
                            D[offsets[j+1][v]+row,offsets[j][w]+col]=signs[edge]*value%prime
        rank,pivots=modular_rank(D,prime)
        matrices[f'D{j}']=D
        records[str(j)]={'shape':list(D.shape),'rank_mod_p':rank,
            'nonzero_entries':int(np.count_nonzero(D)),
            'sha256_int64_little_endian':matrix_digest(D),
            'rank_witness_pivots':pivots}
        print('rank D',j,rank,'seconds',round(monotonic()-started,3),flush=True)
    incoming,outgoing=matrices[f'D{q-1}'],matrices[f'D{q}']
    assert totals[q]*(prime-1)**2 < 2**63
    composition=(outgoing@incoming)%prime
    assert not np.count_nonzero(composition)
    rank_in,rank_out=records[str(q-1)]['rank_mod_p'],records[str(q)]['rank_mod_p']
    defect=totals[q]-rank_in-rank_out
    assert defect>=0
    result={'n':n,'F_bidegree':[r,s],'Hochschild_degree':hh_degree,
        'F_cohomology_degree':r+s-hh_degree,
        'a':a,'b':b,'E_cohomology_degree':q,'highest_weight_e':list(highest),
        'prime':prime,'E_chain_dimensions':{str(j):d for j,d in totals.items() if d},
        'F_adjacent_dimensions':[totals.get(j,0) for j in (q+1,q,q-1)],
        'F_adjacent_ranks':[rank_out,rank_in],
        'differentials':records,'composition_zero_mod_p':True,
        'target_cohomology_dimension_mod_p':defect,
        'characteristic_zero_vanishing_certified':defect==0,
        'rank_justification':'Both actual adjacent matrices computed; modular ranks are rational lower bounds. Rational d^2=0 follows from audited BGG maps acting on the integral B-module.',
        'operator_cache_file':str(cache),'operator_cache_sha256':sha(cache),
        'rational_operator_audit_file':str(audit_path),
        'rational_operator_audit_sha256':sha(audit_path),
        'used_edges':len(used_edges),
        'coefficient_denominators_used':sorted({int(c.q) for e in used_edges for c in maps[e].values()}),
        'sign_system':sign_info,
        'vertices':{str(j):[{'permutation':list(w),'weight':list(B.dotwt[w]),
                            'dimension':dimensions[w],'offset':offsets[j][w]} for w in vertices[j]]
                    for j in needed},
        'source_sha256':{f:sha(f) for f in ['verify_flag_positive_hh.py','typeA_normal_form.py',
            'typeA_streaming_normal_form.py','typeA_support_audit.py','typeA_bgg_maps.py',
            'typeA_bgg_certificate.py','verify_sl6_adjoint_b2.py']},
        'seconds':round(monotonic()-started,3),'cache_statistics':E.statistics()}
    if expected:
        result['matches_note_dimensions']=result['F_adjacent_dimensions']==list(expected[0])
        result['matches_note_ranks']=result['F_adjacent_ranks']==list(expected[1])
        assert result['matches_note_dimensions'] and result['matches_note_ranks']
    output=Path(output or f'flag_sl{n}_r{r}_s{s}_hh{hh_degree}_mod{prime}')
    np.savez_compressed(str(output)+'.npz',**matrices)
    Path(str(output)+'.json').write_text(json.dumps(result,indent=2)+'\n')
    print('RESULT',n,r,s,'F ranks',result['F_adjacent_ranks'],'defect',defect,flush=True)
    return result


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--n',type=int,choices=[4,5],required=True)
    ap.add_argument('--prime',type=int,default=1000003)
    ap.add_argument('--row',help='Optional single r,s pair')
    args=ap.parse_args()
    assert sp.isprime(args.prime)
    cache=(Path('audit_bgg_block_validation/A3_2theta_block.jsonl') if args.n==4
           else Path('flag_sl5_2theta_bgg_maps.jsonl'))
    rows=NOTE_ROWS[args.n]
    if args.row:
        target=tuple(map(int,args.row.split(',')))
        rows=[row for row in rows if row[:2]==target]
        assert rows
    results=[]
    for r,s,dims,ranks in rows:
        result=verify_case(args.n,r,s,(2,)+(0,)*(args.n-2)+(-2,),cache,
            cache.with_suffix('.audit.json'),args.prime,expected=(dims,ranks))
        results.append({k:result[k] for k in ['n','F_bidegree','F_adjacent_dimensions',
            'F_adjacent_ranks','target_cohomology_dimension_mod_p',
            'characteristic_zero_vanishing_certified','matches_note_dimensions',
            'matches_note_ranks','seconds']})
    suffix='_r'+args.row.replace(',','_s') if args.row else ''
    Path(f'flag_sl{args.n}_positive_hh_summary{suffix}.json').write_text(
        json.dumps({'rows':results,'all_vanish':all(x['characteristic_zero_vanishing_certified']
        for x in results)},indent=2)+'\n')


if __name__=='__main__':main()
