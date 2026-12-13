#!/usr/bin/env python3
"""A targeted type-A center BGG calculation in a free integral module.

Exactness below i=a-b follows from totalized HH^s=0 for s<0. Consequently
the rational incoming rank is fixed by the full chain character; an outgoing
modular minor can alone certify vanishing in center degree. The optional
incoming matrix gives a further implementation check for small cases.

This driver does not treat a positive modular cohomology dimension as a
characteristic-zero counterexample. It requires an audited rational PBW cache.
"""
import argparse
import hashlib
import json
from pathlib import Path
import time
import numpy as np
import sympy as sp
from typeA_bgg_maps import TypeABGGMaps
from typeA_bgg_certificate import load_maps,deterministic_signs
from typeA_normal_form import NormalFormE
from typeA_support_audit import TypeACharacters
from verify_sl6_adjoint_b2 import modular_rank,matrix_digest,evaluate_operator


SL6_WEIGHTS={
    'theta':(1,0,0,0,0,-1),
    'omega2_omega4':(1,1,0,0,-1,-1),
    '2omega3':(1,1,1,-1,-1,-1),
    'omega2_2omega5':(1,1,0,0,0,-2),
    '2omega1_omega4':(2,0,0,0,-1,-1),
    '2theta':(2,0,0,0,0,-2),
}


def verify(n,a,b,lam,p,cache,audit_path,output,incoming=True):
    start=time.time();i=a-b;N=n*(n-1)//2
    assert i>=0 and a<=N
    cache=Path(cache);audit_path=Path(audit_path)
    cache_hash=hashlib.sha256(cache.read_bytes()).hexdigest()
    audit=json.loads(audit_path.read_text())
    assert audit['passed']
    assert audit['n']==n
    audit_weight=audit.get('lambda_e_coordinates',audit.get('highest_weight'))
    assert tuple(audit_weight)==tuple(lam), ('wrong audited highest weight',audit_weight,lam)
    if 'operator_cache_sha256' in audit:
        assert audit['operator_cache_sha256']==cache_hash
    B=TypeABGGMaps(n,lam)
    maps=load_maps(cache)
    assert len(maps)==audit['available_maps'], 'cache changed since audit'
    signs,sign_info=deterministic_signs(B)
    E=NormalFormE(n,a,b,p)
    characters=TypeACharacters(n,b)
    char=characters.character(a,b)
    dimensions={w:char.get(characters.pack(B.dotwt[w]),0) for w in B.verts}
    all_totals={q:sum(dimensions[w] for w in B.bylen[q]) for q in range(N+1)}
    forced_incoming=sum((-1)**(i-1-q)*all_totals[q] for q in range(i))
    assert 0<=forced_incoming<=all_totals[i]
    required_outgoing=all_totals[i]-forced_incoming
    qmin=max(0,i-1) if incoming else i
    vertices={q:[w for w in B.bylen[q] if dimensions[w]] for q in range(qmin,i+2)}
    offsets={}
    for q,verts in vertices.items():
        running=0;offsets[q]={}
        for w in verts:
            offsets[q][w]=running
            assert E.space(B.dotwt[w]).dim==dimensions[w]
            running+=dimensions[w]
        assert running==all_totals[q]
    print('case',n,a,b,lam,'chain dimensions',
          {q:d for q,d in all_totals.items() if d},flush=True)
    print('Rational incoming rank forced by negative-HH vanishing',forced_incoming,
          'outgoing rank needed',required_outgoing,flush=True)
    records={};matrices={};used_edges=[]
    for q in range(qmin,i+1):
        D=np.zeros((all_totals[q+1],all_totals[q]),dtype=np.int64)
        for count,w in enumerate(vertices[q]):
            mu=B.dotwt[w];so=offsets[q][w]
            for v in B.covers[w]:
                if v not in offsets[q+1]:continue
                edge=(w,v)
                assert edge in maps, ('uncached PBW edge',edge,q+1)
                poly=maps[edge]
                # Verify the weight shift independently before applying.
                delta=tuple(B.dotwt[v][t]-mu[t] for t in range(n))
                for word,c in poly.items():
                    weight=[0]*n
                    for z in word:
                        aa,bb=B.S.roots[z];weight[aa]+=1;weight[bb]-=1
                    assert tuple(weight)==delta
                    assert int(c.q)%p
                used_edges.append(edge)
                columns=evaluate_operator(E,mu,poly,B.S,p)
                to=offsets[q+1][v]
                for col,entries in enumerate(columns):
                    for row,value in entries.items():
                        D[to+row,so+col]=signs[edge]*value%p
            if count%10==9 or count+1==len(vertices[q]):
                print('d',q,'source vertices',count+1,'/',len(vertices[q]),
                      'seconds',round(time.time()-start,3),flush=True)
                np.save(str(output)+f'.D{q}.checkpoint.npy',D)
        rank,pivots=modular_rank(D,p)
        records[str(q)]={'shape':list(D.shape),'rank_mod_p':rank,
            'nonzero_entries':int(np.count_nonzero(D)),
            'sha256_int64_little_endian':matrix_digest(D),
            'rank_witness_pivots':pivots}
        matrices[f'D{q}']=D
        print('rank d',q,'=',rank,flush=True)
    compositions={}
    if incoming and i:
        left,right=matrices[f'D{i}'],matrices[f'D{i-1}']
        assert left.shape[1]*(p-1)**2<2**63
        product=(left@right)%p
        count=int(np.count_nonzero(product));assert count==0
        compositions[f'D{i}_D{i-1}']={'shape':list(product.shape),'nonzero_entries':count}
    outgoing=records[str(i)]['rank_mod_p']
    assert outgoing<=required_outgoing, 'incompatible with rational exactness below center'
    if incoming and i:
        assert records[str(i-1)]['rank_mod_p']<=forced_incoming
    modular_cohomology=(all_totals[i]-outgoing-
        (records[str(i-1)]['rank_mod_p'] if i else 0)) if incoming else None
    result={'n':n,'a':a,'b':b,'i':i,'j':a+b,'k':-2*a,
        'highest_weight_e':list(lam),'prime':p,
        'all_chain_dimensions':{str(q):d for q,d in all_totals.items() if d},
        'rational_incoming_rank_from_negative_HH_vanishing':forced_incoming,
        'outgoing_rank_required_for_vanishing':required_outgoing,
        'differentials':records,'compositions':compositions,
        'target_cohomology_dimension_mod_p':modular_cohomology,
        'characteristic_zero_vanishing_certified':outgoing==required_outgoing,
        'operator_cache_file':cache.name,'operator_cache_sha256':cache_hash,
        'rational_operator_audit_file':audit_path.name,
        'rational_operator_audit_sha256':hashlib.sha256(audit_path.read_bytes()).hexdigest(),
        'coefficient_denominators_used':sorted({int(c.q) for e in used_edges for c in maps[e].values()}),
        'sign_system':sign_info,
        'vertices':{str(q):[{'permutation':list(w),'weight':list(B.dotwt[w]),
                            'dimension':dimensions[w],'offset':offsets[q][w]}
                           for w in vertices[q]] for q in vertices},
        'source_sha256':{name:hashlib.sha256(Path(name).read_bytes()).hexdigest()
                        for name in ['typeA_normal_form.py','verify_typeA_center_bgg.py',
                                     'verify_sl6_adjoint_b2.py','typeA_support_audit.py']},
        'seconds':round(time.time()-start,3)}
    np.savez_compressed(str(output)+'.npz',**matrices)
    Path(str(output)+'.json').write_text(json.dumps(result,indent=2)+'\n')
    for q in range(qmin,i+1):
        Path(str(output)+f'.D{q}.checkpoint.npy').unlink(missing_ok=True)
    print('RESULT',a,b,lam,'rational incoming',forced_incoming,'modular outgoing',outgoing,
          'vanishing',result['characteristic_zero_vanishing_certified'],
          'seconds',result['seconds'],flush=True)
    return result


if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--n',type=int,default=6)
    ap.add_argument('--a',type=int,required=True)
    ap.add_argument('--b',type=int,default=3)
    ap.add_argument('--label',default='theta')
    ap.add_argument('--highest-weight')
    ap.add_argument('--prime',type=int,default=1000003)
    ap.add_argument('--cache')
    ap.add_argument('--audit')
    ap.add_argument('--output')
    ap.add_argument('--outgoing-only',action='store_true')
    args=ap.parse_args()
    if args.highest_weight:
        lam=tuple(map(int,args.highest_weight.split(',')))
    elif args.n==6: lam=SL6_WEIGHTS[args.label]
    elif args.label=='theta': lam=(1,)+(0,)*(args.n-2)+(-1,)
    else: raise ValueError('Supply e-coordinate highest weight outside sl6')
    assert len(lam)==args.n and sum(lam)==0
    assert all(lam[t]>=lam[t+1] for t in range(args.n-1))
    assert sp.isprime(args.prime) and args.prime<2**26
    cache=args.cache or ('sl6_adjoint_bgg_maps_full.jsonl' if args.n==6 and args.label=='theta'
                       else f'sl{args.n}_{args.label}_bgg_maps.jsonl')
    audit=args.audit or ('audit_bgg_sl6_full.json' if args.n==6 and args.label=='theta'
                       else str(Path(cache).with_suffix('.audit.json')))
    output=args.output or f'sl{args.n}_a{args.a}_b{args.b}_{args.label}_mod{args.prime}'
    verify(args.n,args.a,args.b,lam,args.prime,cache,audit,output,not args.outgoing_only)
