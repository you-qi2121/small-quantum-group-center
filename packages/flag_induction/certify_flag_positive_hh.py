#!/usr/bin/env python3
"""Check original-matrix minors for every flag-induction positive-HH input.

This checker does not import the BGG assembly or modular rank code. It
checks the saved arrays, source/cache identities, independently evaluates
two selected determinants per case, and checks the adjacent composition.
The rational complex property also uses the exact PBW audit and the
mathematically established integral B-module; see the accompanying proof.
"""
import hashlib
import json
from pathlib import Path
from time import monotonic
import numpy as np

EXPECTED={
 4:{(3,3):((6,3,0),(3,0)),(3,4):((26,4,0),(4,0))},
 5:{(3,4):((12,8,0),(8,0)),(3,5):((76,26,4),(22,4)),
    (3,6):((180,58,5),(53,5)),(3,7):((272,59,4),(55,4)),
    (3,8):((239,44,4),(40,4)),(4,4):((141,60,10),(50,10)),
    (4,5):((574,212,24),(188,24)),(4,6):((1326,344,36),(309,35)),
    (4,7):((1705,366,40),(326,40)),(5,5):((2189,580,66),(518,62)),
    (5,6):((4251,950,112),(838,112))}}

def sha(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()

def determinant(A,p):
    """Independent column elimination of a selected original square minor."""
    A=np.array(A,dtype=np.int64,copy=True)%p
    n=A.shape[0]
    assert A.shape==(n,n)
    value=1
    for k in range(n):
        candidates=np.flatnonzero(A[k,k:])
        assert len(candidates),('singular selected minor',k,n)
        j=k+int(candidates[0])
        if j!=k:
            A[:,[j,k]]=A[:,[k,j]]
            value=-value
        pivot=int(A[k,k]);value=value*pivot%p
        if k+1<n:
            factors=A[k,k+1:]*pow(pivot,-1,p)%p
            A[k+1:,k+1:]=(A[k+1:,k+1:]-A[k+1:,k,None]*factors[None,:])%p
    assert value
    return int(value)

def main(only_sizes=None, output_stem='FLAG_POSITIVE_HH_CERTIFICATE'):
    start=monotonic();root=Path(__file__).resolve().parent
    results=[]
    for n,rows in EXPECTED.items():
        if only_sizes is not None and n not in only_sizes:continue
        for (r,s),(expected_dims,expected_ranks) in rows.items():
            path=root/f'flag_sl{n}_r{r}_s{s}_hh2_mod1000003.json'
            data=json.loads(path.read_text());q=data['E_cohomology_degree'];p=data['prime']
            assert p==1000003 and data['n']==n and data['F_bidegree']==[r,s]
            assert data['Hochschild_degree']==2 and data['F_cohomology_degree']==r+s-2
            N=n*(n-1)//2
            assert (data['a'],data['b'],q)==(N-r,s,N-r-s+2)
            assert data['highest_weight_e']==[2]+[0]*(n-2)+[-2]
            for name,digest in data['source_sha256'].items():
                assert sha(root/name)==digest,('changed assembly source',name)
            cache=root/data['operator_cache_file'];auditpath=root/data['rational_operator_audit_file']
            assert sha(cache)==data['operator_cache_sha256']
            assert sha(auditpath)==data['rational_operator_audit_sha256']
            audit=json.loads(auditpath.read_text())
            assert audit['passed'] and not audit['failures']
            assert audit['n']==n and audit['lambda_e_coordinates']==data['highest_weight_e']
            assert audit['operator_cache_sha256']==sha(cache)
            assert audit['available_maps']==audit['total_edges']
            assert audit['incomplete_diamonds']==0 and audit['missing_edges_entire_graph']==0
            assert audit['diamond_verification_method']=='exact full PBW product expansion over Q'
            assert data['coefficient_denominators_used']==[1]
            dims={int(k):v for k,v in data['E_chain_dimensions'].items()}
            assert tuple(dims.get(j,0) for j in (q+1,q,q-1))==expected_dims
            minors=[]
            npz=path.with_suffix('.npz')
            with np.load(npz,allow_pickle=False) as arrays:
                assert set(arrays.files)=={f'D{q-1}',f'D{q}'}
                for j in (q-1,q):
                    D=arrays[f'D{j}'];record=data['differentials'][str(j)]
                    assert D.dtype==np.int64 and list(D.shape)==record['shape']
                    assert D.shape==(dims.get(j+1,0),dims.get(j,0))
                    assert hashlib.sha256(np.asarray(D,dtype='<i8').tobytes()).hexdigest()==record['sha256_int64_little_endian']
                    assert int(np.count_nonzero(D))==record['nonzero_entries']
                    if D.size:assert int(D.min())>=0 and int(D.max())<p
                    pivots=record['rank_witness_pivots']
                    rr=[v['row'] for v in pivots];cc=[v['column'] for v in pivots]
                    rank=record['rank_mod_p']
                    assert rank==len(rr)==len(set(rr))==len(cc)==len(set(cc))
                    assert all(0<=i<D.shape[0] for i in rr) and all(0<=i<D.shape[1] for i in cc)
                    det=determinant(D[np.ix_(rr,cc)],p)
                    minors.append({'E_differential_degree':j,'rank_lower_bound':rank,
                        'determinant_mod_p':det,'original_rows':rr,'original_columns':cc})
                assert dims[q]*(p-1)**2<2**63
                composition=(arrays[f'D{q}']@arrays[f'D{q-1}'])%p
                assert not np.count_nonzero(composition)
            ranks=(minors[1]['rank_lower_bound'],minors[0]['rank_lower_bound'])
            assert ranks==expected_ranks and sum(ranks)==expected_dims[1]
            results.append({'n':n,'r':r,'s':s,'F_adjacent_dimensions':list(expected_dims),
                'F_adjacent_rank_lower_bounds':list(ranks),'cohomology_over_Q':0,
                'minors':minors,'record_file':path.name,'record_sha256':sha(path),
                'matrix_file':npz.name,'matrix_sha256':sha(npz)})
            print('PASS',n,r,s,'ranks',ranks,'minor determinants',
                  [m['determinant_mod_p'] for m in minors],flush=True)
    result={'status':'PASS','number_of_cases':len(results),'prime':1000003,
        'independent_of_matrix_assembly_and_rank_code':True,
        'both_adjacent_original_matrix_minors_checked':True,
        'no_negative_Hochschild_rank_shortcut':True,
        'claim':'All listed positive-Hochschild multiplicities vanish over Q. Exhaustiveness is a separate flag-support certificate.',
        'cases':results,'seconds':round(monotonic()-start,3),
        'checker_sha256':sha(__file__)}
    (root/(output_stem+'.json')).write_text(json.dumps(result,indent=2)+'\n')
    lines=['Flag-induction positive-Hochschild BGG certificate: PASS',
           f'{len(results)}/{len(results)} cases; both adjacent original-matrix minors checked modulo 1000003.',
           'Rational ranks are exact because the two lower bounds sum to the middle dimension.',
           'No inference of incoming rank from negative-Hochschild exactness is used.',
           '', 'n  r  s  Cprev  Cmiddle  Cnext  rank_in  rank_out']
    for x in results:
        lines.append(' '.join(map(str,[x['n'],x['r'],x['s'],*x['F_adjacent_dimensions'],*x['F_adjacent_rank_lower_bounds']])))
    lines+=['',f"Independent minor check elapsed seconds: {result['seconds']}",
            'Completeness of the cases must also be checked by the flag-support iteration.']
    (root/(output_stem+'.txt')).write_text('\n'.join(lines)+'\n')
    print('ALL PASS',len(results),'seconds',result['seconds'],flush=True)

if __name__=='__main__':main()
