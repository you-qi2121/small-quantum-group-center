#!/usr/bin/env python3
"""Verify saved rank witnesses and assemble the complete SL6 b=2 certificate.

This is a quick check of the stored matrices, not a replacement for the
rational PBW and integral module audits.  All determinants are exact mod p.
"""
import hashlib
import json
from pathlib import Path
import numpy as np
from verify_sl6_adjoint_b2 import matrix_digest
from typeA_bgg_certificate import load_maps
from typeA_support_audit import TypeACharacters


def determinant(A,p):
    A=np.array(A,dtype=np.int64,copy=True)%p
    assert A.shape[0]==A.shape[1]
    d=1
    for k in range(len(A)):
        candidates=np.flatnonzero(A[k:,k])
        if not len(candidates): return 0
        q=k+int(candidates[0])
        if q!=k:
            A[[q,k]]=A[[k,q]];d=-d%p
        pivot=int(A[k,k]);d=d*pivot%p
        if k+1<len(A):
            fac=A[k+1:,k]*pow(pivot,-1,p)%p
            A[k+1:,k+1:]=(A[k+1:,k+1:]-fac[:,None]*A[k,k+1:][None,:])%p
    return d


def main():
    root=Path(__file__).resolve().parent
    import os
    os.chdir(root)
    audit=json.loads(Path('audit_bgg_sl6_full.json').read_text())
    assert audit['passed'] and audit['maps_checked']==3708
    assert audit['completed_diamonds_checked']==9234
    assert audit['coefficient_denominator_primes']==[]
    full=load_maps('sl6_adjoint_bgg_maps_full.jsonl')
    if Path('sl6_adjoint_bgg_maps.jsonl').exists():
        partial=load_maps('sl6_adjoint_bgg_maps.jsonl')
        assert all(full[e]==v for e,v in partial.items())
    assert all(c.q==1 for poly in full.values() for c in poly.values())
    rows=[];minor_records=[]
    for a in range(2,12):
        stem=f'sl6_a{a}_adjoint_b2_mod1000003'
        record=json.loads(Path(stem+'.json').read_text())
        matrices=np.load(stem+'.npz');p=record['prime'];i=a-2
        for q,d in record['differentials'].items():
            D=matrices['D'+q]
            assert list(D.shape)==d['shape']
            assert matrix_digest(D)==d['sha256_int64_little_endian']
            rr=[x['row'] for x in d['rank_witness_pivots']]
            cc=[x['column'] for x in d['rank_witness_pivots']]
            assert len(rr)==len(set(rr))==d['rank']
            assert len(cc)==len(set(cc))==d['rank']
            det=determinant(D[np.ix_(rr,cc)],p)
            assert det, ('zero rank witness',a,q)
            minor_records.append({'a':a,'differential_degree':int(q),
                                  'rank_lower_bound':d['rank'],
                                  'minor_rows':rr,'minor_columns':cc,
                                  'determinant_mod_p':det})
        for q in record['compositions']:
            assert not np.any((matrices['D'+str(int(q)+1)]@matrices['D'+q])%p)
        dims=record['chain_dimensions']
        incoming=record['differentials'][str(i-1)]['rank'] if i else 0
        outgoing=record['differentials'][str(i)]['rank']
        middle=dims[str(i)]
        assert incoming+outgoing==middle
        rows.append({'a':a,'b':2,'i':i,
                     'dimension_before':dims[str(i-1)] if i else 0,
                     'dimension_middle':middle,'dimension_after':dims[str(i+1)],
                     'rank_incoming_mod_p':incoming,'rank_outgoing_mod_p':outgoing,
                     'adjoint_multiplicity_over_Q':0})
    C=TypeACharacters(6,2)
    support=[C.audit(a,2) for a in range(2,16)]
    zero=[0]*6;theta=[1,0,0,0,0,-1]
    for rec in support:
        candidates=[x['highest_weight_e'] for x in rec['candidates']]
        assert candidates==([theta,zero] if rec['a']<=11 else [zero])
    source_files=['typeA_bgg_maps.py','typeA_shapovalov.py',
                  'typeA_bgg_certificate.py','typeA_normal_form.py',
                  'typeA_support_audit.py','verify_sl6_adjoint_b2.py',
                  'audit_bgg_maps.py','audit_module_normal_form.py',
                  'sl6_adjoint_bgg_maps_full.jsonl']
    source_hashes={name:hashlib.sha256(Path(name).read_bytes()).hexdigest()
                   for name in source_files}
    certificate={
        'statement':'Every z0^(a,2) for sl6 is SL6-trivial, for 2<=a<=15.',
        'prime':1000003,'normality_or_full_center_claim':False,
        'rational_operator_maps_audited':3708,
        'rational_diamonds_audited':9234,
        'all_PBW_coefficients_integral':True,
        'b2_support_exhaustive':support,
        'adjoint_rank_table':rows,'nonzero_minor_certificates':minor_records,
        'source_sha256':source_hashes,
        'lifting_argument':'Nonzero modular minors give rational rank lower '
          'bounds. Integral free chain groups have unchanged dimensions. '
          'Rational BGG square identities give rank_in+rank_out<=dim_middle. '
          'The modular ranks sum to dim_middle, forcing rational cohomology zero.'}
    Path('SL6_B2_CERTIFICATE.json').write_text(json.dumps(certificate,indent=2)+'\n')
    print('a | C^(i-1) | C^i | C^(i+1) | rank incoming | rank outgoing | H^i')
    for r in rows:
        print(' | '.join(str(r[k]) for k in ('a','dimension_before',
            'dimension_middle','dimension_after','rank_incoming_mod_p',
            'rank_outgoing_mod_p','adjoint_multiplicity_over_Q')))
    positive_minors=sum(x['rank_lower_bound']>0 for x in minor_records)
    print('All stored compositions and all',positive_minors,'positive-size nonzero minors verified.')
    print('Complete b=2 support audited for a=2,...,15.')


if __name__=='__main__':
    main()
