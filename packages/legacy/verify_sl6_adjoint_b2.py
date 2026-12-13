#!/usr/bin/env python3
"""Exact finite-field BGG ranks in the adjoint, b=2 column for sl_6.

Operators are read from the rational PBW cache.  The module action uses an
integral free normal form, so every matrix is a reduction of a characteristic
zero BGG matrix.  A rank-sum equal to the middle dimension certifies zero
cohomology over Q.  The rational square and sign certificates must accompany
this computation.  No claim of full-center G-invariance is made by this file.
"""
import argparse
import hashlib
import json
from pathlib import Path
import time
import numpy as np
import sympy as sp
from typeA_bgg_maps import TypeABGGMaps
from typeA_bgg_certificate import load_maps, deterministic_signs
from typeA_normal_form import TargetedE
from typeA_support_audit import TypeACharacters


def modular_rank(A, p):
    """Forward elimination with exact int64 modular operations (p<2^26)."""
    if p >= 2**26:
        raise ValueError('Use p < 2**26 for the int64 multiplication bound')
    A=np.array(A,dtype=np.int64,copy=True)%p
    rank=0;pivots=[]
    original_rows=list(range(len(A)))
    for col in range(A.shape[1]):
        nonzero=np.flatnonzero(A[rank:,col])
        if not len(nonzero):
            continue
        q=rank+int(nonzero[0])
        if q!=rank:
            A[[rank,q]]=A[[q,rank]]
            original_rows[rank],original_rows[q]=original_rows[q],original_rows[rank]
        pivot_value=int(A[rank,col])
        pivots.append({'row':original_rows[rank], 'column':col,
                       'elimination_pivot':pivot_value})
        A[rank,col:]=(A[rank,col:]*pow(pivot_value,-1,p))%p
        rows=np.flatnonzero(A[rank+1:,col])+rank+1
        if len(rows):
            fac=A[rows,col].copy()
            A[rows,col:]=(A[rows,col:]-fac[:,None]*A[rank,col:][None,:])%p
        rank+=1
        if rank==min(A.shape):
            break
    return rank,pivots


def matrix_digest(A):
    return hashlib.sha256(np.asarray(A,dtype='<i8').tobytes()).hexdigest()


def evaluate_operator(E,mu,poly,S,p):
    source_dim=E.space(mu).dim
    total=[{} for _ in range(source_dim)]
    for word,c in poly.items():
        c=sp.Rational(c)
        assert int(c.q)%p, 'bad prime dividing a PBW coefficient denominator'
        scalar=int(c.p)%p*pow(int(c.q)%p,-1,p)%p
        if not scalar:
            continue
        for col in range(source_dim):
            nu=mu;v={col:1}
            for z in reversed(word):
                nu,v=E.apply_root_vec(S.roots[z],nu,v)
                if not v:
                    break
            dest=total[col]
            for row,value in v.items():
                dest[row]=(dest.get(row,0)+scalar*value)%p
    return [{r:v for r,v in col.items() if v} for col in total]


def verify(a,p,cache,output,include_previous=True):
    start=time.time();i=a-2
    B=TypeABGGMaps(6,(1,0,0,0,0,-1))
    maps=load_maps(cache)
    signs,sign_info=deterministic_signs(B)
    E=TargetedE(a+2,-2*a,p=p,n=6)
    characters=TypeACharacters(6,2)
    char=characters.character(a,2)
    dimensions={w:char.get(characters.pack(B.dotwt[w]),0) for w in B.verts}
    qmin=max(0,i-2) if include_previous else max(0,i-1)
    vertices={q:[w for w in B.bylen[q] if dimensions[w]] for q in range(qmin,i+2)}
    offsets={};totals={}
    for q,verts in vertices.items():
        running=0;offsets[q]={}
        for w in verts:
            offsets[q][w]=running
            assert E.space(B.dotwt[w]).dim==dimensions[w], ('dimension',a,w)
            running+=dimensions[w]
        totals[q]=running
    print('a',a,'prime',p,'chain dimensions',totals,flush=True)
    records={};matrices={};used_edges=[]
    for q in range(qmin,i+1):
        D=np.zeros((totals[q+1],totals[q]),dtype=np.int64)
        for count,w in enumerate(vertices[q]):
            mu=B.dotwt[w];so=offsets[q][w]
            for v in B.covers[w]:
                if v not in offsets[q+1]:
                    continue
                edge=(w,v)
                if edge not in maps:
                    raise ValueError(('PBW map not cached',edge,'target length',q+1))
                used_edges.append(edge)
                cols=evaluate_operator(E,mu,maps[edge],B.S,p)
                to=offsets[q+1][v]
                for col,entries in enumerate(cols):
                    for row,value in entries.items():
                        D[to+row,so+col]=signs[edge]*value%p
            if count%10==9 or count==len(vertices[q])-1:
                print('a',a,'d'+str(q),'source vertices',count+1,'/',len(vertices[q]),
                      'seconds',round(time.time()-start,2),flush=True)
                # A recoverable checkpoint after each group of source vertices.
                np.save(str(output)+'.D'+str(q)+'.checkpoint.npy',D)
        rank,pivots=modular_rank(D,p)
        records[str(q)]={'shape':list(D.shape),'rank':rank,
                         'nonzero_entries':int(np.count_nonzero(D)),
                         'sha256_int64_little_endian':matrix_digest(D),
                         'rank_witness_pivots':pivots}
        matrices['D'+str(q)]=D
        print('a',a,'rank d'+str(q),rank,flush=True)
    compositions={}
    for q in range(qmin,i):
        # The inner dimension here is <=502 for the intended cases; p=1e6
        # therefore keeps the raw dot product within signed int64.
        left,right=matrices['D'+str(q+1)],matrices['D'+str(q)]
        assert left.shape[1]*(p-1)**2 < 2**63
        prod=(left@right)%p
        nonzeros=int(np.count_nonzero(prod))
        compositions[str(q)]={'shape':list(prod.shape),'nonzero_entries':nonzeros}
        assert nonzeros==0, ('not a complex',q)
    incoming_rank=records[str(i-1)]['rank'] if i else 0
    multiplicity=totals[i]-incoming_rank-records[str(i)]['rank']
    assert multiplicity>=0
    matrixpath=Path(str(output)+'.npz')
    np.savez_compressed(matrixpath,**matrices)
    denominator_set=sorted({int(c.q) for e in used_edges for c in maps[e].values()})
    assert all(d%p for d in denominator_set)
    vertex_records={str(q):[{'permutation':list(w),'weight':list(B.dotwt[w]),
                             'dimension':dimensions[w],'offset':offsets[q][w]}
                            for w in vertices[q]] for q in vertices}
    result={'n':6,'a':a,'b':2,'i':i,'j':a+2,'k':-2*a,
            'highest_weight_e':[1,0,0,0,0,-1], 'prime':p,
            'chain_dimensions':{str(q):d for q,d in totals.items()},
            'differentials':records,'compositions':compositions,
            'target_cohomology_dimension_mod_p':multiplicity,
            'characteristic_zero_vanishing_certified_by_rank_sum':multiplicity==0,
            'coefficient_denominators_used':denominator_set,
            'all_denominators_invertible_mod_p':True,
            'integral_module_basis':'Sym^s(u) tensor exterior^(b-s)(u) tensor exterior^(a+s)(n)',
            'operator_cache_sha256':hashlib.sha256(Path(cache).read_bytes()).hexdigest(),
            'sign_system':sign_info,'vertices':vertex_records,
            'seconds':round(time.time()-start,3)}
    Path(str(output)+'.json').write_text(json.dumps(result,indent=2)+'\n')
    for q in range(qmin,i+1):
        Path(str(output)+'.D'+str(q)+'.checkpoint.npy').unlink(missing_ok=True)
    print('RESULT a',a,'ranks',[(q,r['rank']) for q,r in records.items()],
          'multiplicity',multiplicity,'seconds',result['seconds'],flush=True)
    return result


if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--a',type=int,default=8)
    ap.add_argument('--prime',type=int,default=1000003)
    ap.add_argument('--cache',default='sl6_adjoint_bgg_maps_full.jsonl')
    ap.add_argument('--output')
    ap.add_argument('--omit-previous',action='store_true')
    args=ap.parse_args()
    assert 2<=args.a<=15
    assert sp.isprime(args.prime)
    output=args.output or f'sl6_a{args.a}_adjoint_b2_mod{args.prime}'
    verify(args.a,args.prime,args.cache,output,not args.omit_previous)
