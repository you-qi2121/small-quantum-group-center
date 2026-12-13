"""Generic positive-F BGG certificates, using the frozen independent model.

Default resource guards are intentional.  --dimensions-only estimates a
case without assembling differential matrices.  Existing outputs are never
overwritten unless --replace is explicitly supplied.

Example:
  python flag_audit_positive_F_certificate.py --n 6 \
    --highest-weight 2,0,0,0,0,-2 --label 2theta --case 3,5 \
    --cache sl6_2theta_bgg_maps_full.jsonl
"""

import argparse
import gzip
import hashlib
import json
from math import comb
from pathlib import Path
import time

import numpy as np
import sympy as sp

from flag_audit_positive_F import (PositiveF, inverse, matrix, compose_zero,
                                   modular_rank, matrix_digest)
from typeA_bgg_maps import TypeABGGMaps
from typeA_bgg_certificate import load_maps, deterministic_signs


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def estimate(n,r,s):
    N=n*(n-1)//2
    ag=sum(comb(N,r-c)*comb(N+c-1,c) for c in range(min(r,s)+1)
           if 0<=r-c<=N)
    beta=sum(comb(N,s-c) for c in range(min(r,s)+1) if 0<=s-c<=N)
    fiber=sum(comb(N,r-c)*comb(N,s-c)*comb(N+c-1,c)
              for c in range(min(r,s)+1) if 0<=r-c<=N and 0<=s-c<=N)
    return {'alpha_gamma_pairs':ag,'beta_monomials':beta,
            'full_fiber_dimension':fiber}


def save_integer_csr(M,path):
    rows=[{} for _ in range(M['rows'])]
    for j,col in enumerate(M['columns']):
        for i,c in col.items():
            assert c.denominator==1,'This certificate requires integer maps'
            value=c.numerator
            assert -(1<<63)<=value<(1<<63),'Integer entry does not fit int64'
            rows[i][j]=value
    ptr=[0];indices=[];data=[]
    for row in rows:
        for j,c in sorted(row.items()):indices.append(j);data.append(c)
        ptr.append(len(data))
    np.savez_compressed(path,shape=np.array([M['rows'],M['cols']],dtype=np.int64),
                        indptr=np.array(ptr,dtype=np.int64),
                        indices=np.array(indices,dtype=np.int64),
                        data=np.array(data,dtype=np.int64))
    return {'path':str(path),'format':'csr-exact-integer-int64-v1',
            'shape':[M['rows'],M['cols']],'nonzero_entries':len(data),
            'maximum_absolute_entry':max(map(abs,data),default=0),
            'sha256':sha(path),'canonical_sparse_matrix_sha256':matrix_digest(M)}


def original_minor(path,rows,columns,p):
    """Reload the ORIGINAL CSR and verify its selected minor independently.

    Dense row Gaussian elimination is unrelated to the sparse column
    elimination used to select these original coordinates.
    """
    assert len(rows)==len(columns)
    rank=len(rows)
    selected={c:j for j,c in enumerate(columns)}
    A=np.zeros((rank,rank),dtype=np.int64)
    with np.load(path,allow_pickle=False) as z:
        ptr=z['indptr'];indices=z['indices'];data=z['data']
        for i,row in enumerate(rows):
            for pos in range(int(ptr[row]),int(ptr[row+1])):
                col=int(indices[pos])
                if col in selected:A[i,selected[col]]=int(data[pos])%p
    determinant=1
    for k in range(rank):
        available=np.flatnonzero(A[k:,k])
        assert len(available),('singular_selected_minor',k)
        pivot=k+int(available[0])
        if pivot!=k:
            A[[k,pivot]]=A[[pivot,k]]
            determinant=-determinant
        value=int(A[k,k])
        determinant=determinant*value%p
        inverse_pivot=pow(value,-1,p)
        for i in np.flatnonzero(A[k+1:,k])+k+1:
            factor=int(A[i,k])*inverse_pivot%p
            A[i,k:]=(A[i,k:]-factor*A[k,k:])%p
    assert determinant%p
    return {'original_rows':rows,'original_columns':columns,
            'minor_size':rank,'prime':p,'determinant_mod_p':determinant%p,
            'verification':'Reloaded exact integer CSR; independent row elimination',
            'passed':True}


def basis_record(F,B,degrees):
    out={}
    for q in degrees:
        blocks=[];offset=0
        for w in B.bylen[q]:
            mu=tuple(-x for x in B.dotwt[w]);basis=F.space(mu)
            if basis:
                blocks.append({'note_permutation':list(inverse(w)),
                               'negative_verma_permutation':list(w),
                               'weight':list(mu),'offset':offset,
                               'basis':[[list(A),list(BB),list(G)] for A,BB,G in basis]})
                offset+=len(basis)
        out[str(q)]={'dimension':offset,'blocks':blocks}
    return {'root_order':[list(r) for r in F.roots],
            'basis_convention':'alpha wedge, beta wedge, gamma symmetric word',
            'cochain_degrees':out}


def run(args,B,signs,audit,r,s):
    start=time.monotonic()
    costs=estimate(args.n,r,s)
    assert costs['alpha_gamma_pairs']<=args.max_alpha_gamma_pairs,(
        'alpha/gamma precomputation guard',costs,args.max_alpha_gamma_pairs)
    q=r+s-args.hh_degree
    N=args.n*(args.n-1)//2
    assert 1<=q<=N,'This driver currently requires incoming degree q-1 >=0'
    stem=Path('%s_sl%d_%s_r%d_s%d'%(args.prefix,args.n,args.label,r,s))
    paths={kind:Path(str(stem)+suffix) for kind,suffix in {
        'record':'.json','incoming':'.incoming.integer.npz',
        'outgoing':'.outgoing.integer.npz','bases':'.bases.json.gz'}.items()}
    if not args.dimensions_only and not args.replace:
        assert not any(p.exists() for p in paths.values()),('existing_output',str(stem))
    F=PositiveF(args.n,r,s)
    dimensions=[sum(len(F.space(tuple(-x for x in B.dotwt[w]))) for w in B.bylen[d])
                for d in (q-1,q,q+1)]
    print('case_dimensions',r,s,dimensions,'costs',json.dumps(costs),flush=True)
    if args.dimensions_only:
        PositiveF.space.cache_clear()
        return {'r':r,'s':s,'q':q,'dimensions':dimensions,'cost_estimate':costs}
    assert max(dimensions)<=args.max_chain_dimension,('chain dimension guard',dimensions)
    incoming=matrix(F,B,signs,q-1)
    outgoing=matrix(F,B,signs,q)
    assert [incoming['cols'],incoming['rows'],outgoing['rows']]==dimensions
    products=compose_zero(outgoing,incoming)
    records={}
    for kind,M in [('incoming',incoming),('outgoing',outgoing)]:
        artifact=save_integer_csr(M,paths[kind])
        rank,rows,columns=modular_rank(M,args.prime)
        assert rank<=args.max_minor_order,('minor verification guard',rank)
        witness=original_minor(paths[kind],rows,columns,args.prime)
        records[kind]={'modular_rank':rank,'artifact':artifact,'original_minor':witness}
    middle=dimensions[1]
    rank_sum=records['incoming']['modular_rank']+records['outgoing']['modular_rank']
    assert rank_sum<=middle
    zero=rank_sum==middle
    bases=basis_record(F,B,(q-1,q,q+1))
    with gzip.open(paths['bases'],'wt',encoding='utf-8') as stream:
        json.dump(bases,stream,separators=(',',':'))
    source_names=['flag_audit_positive_F_certificate.py','flag_audit_positive_F.py',
                  'typeA_bgg_maps.py','typeA_bgg_certificate.py','typeA_shapovalov.py']
    record={'status':'CERTIFIED_VANISHING' if zero else 'RANK_LOWER_BOUNDS_ONLY',
            'n':args.n,'highest_weight_parameter':list(B.lam),
            'label_convention':'Multiplicity of L_lambda dual in H(F)',
            'r':r,'s':s,'positive_HH_degree':args.hh_degree,
            'cohomological_degree':q,'chain_dimensions':dimensions,
            'cost_estimate':costs,'operator_cache':args.cache,
            'operator_cache_sha256':sha(args.cache),
            'operator_audit_path':str(Path(args.cache).with_suffix('.audit.json')),
            'operator_audit_sha256':sha(Path(args.cache).with_suffix('.audit.json')),
            'operator_audit_method':audit['diamond_verification_method'],
            'source_sha256':{name:sha(name) for name in source_names},
            'exact_integer_composition_zero':True,
            'exact_composition_scalar_products':products,
            'differentials':records,
            'cohomology_dimension_upper_bound':middle-rank_sum,
            'rational_cohomology_vanishes':zero,
            'basis_artifact':{'path':str(paths['bases']),'sha256':sha(paths['bases'])},
            'seconds':round(time.monotonic()-start,3)}
    paths['record'].write_text(json.dumps(record,indent=2)+'\n')
    print(record['status'],str(paths['record']),
          [records[k]['modular_rank'] for k in ('incoming','outgoing')],
          'seconds',record['seconds'],flush=True)
    PositiveF.simple.cache_clear();PositiveF.root.cache_clear();PositiveF.space.cache_clear()
    return record


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--n',type=int,required=True)
    ap.add_argument('--highest-weight',required=True)
    ap.add_argument('--label',required=True)
    ap.add_argument('--case',action='append',required=True,help='r,s, repeatable')
    ap.add_argument('--cache',required=True)
    ap.add_argument('--hh-degree',type=int,default=2)
    ap.add_argument('--prime',type=int,default=1009)
    ap.add_argument('--prefix',default='flag_audit')
    ap.add_argument('--max-alpha-gamma-pairs',type=int,default=2_000_000)
    ap.add_argument('--max-chain-dimension',type=int,default=20_000)
    ap.add_argument('--max-minor-order',type=int,default=2500)
    ap.add_argument('--dimensions-only',action='store_true')
    ap.add_argument('--replace',action='store_true')
    args=ap.parse_args()
    highest=tuple(map(int,args.highest_weight.split(',')))
    assert len(highest)==args.n and sum(highest)==0
    assert all(a>=b for a,b in zip(highest,highest[1:]))
    assert 2<=args.prime<1_000_000 and sp.isprime(args.prime)
    audit=json.loads(Path(args.cache).with_suffix('.audit.json').read_text())
    assert audit['passed'] and not audit['failures']
    assert audit['n']==args.n and tuple(audit['lambda_e_coordinates'])==highest
    assert audit['operator_cache_sha256']==sha(args.cache)
    assert audit.get('missing_requested_edges',0)==0
    assert not audit['coefficient_denominator_primes']
    B=TypeABGGMaps(args.n,highest)
    B.maps=load_maps(args.cache)
    assert set(B.maps)==set(B.edges)
    assert all(c.q==1 for p in B.maps.values() for c in p.values())
    signs,_=deterministic_signs(B)
    for item in args.case:
        r,s=map(int,item.split(','))
        assert r>=0 and s>=0
        run(args,B,signs,audit,r,s)


if __name__=='__main__':main()
