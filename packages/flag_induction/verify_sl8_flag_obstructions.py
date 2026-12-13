#!/usr/bin/env python3
"""Verify completed inputs toward SL8 and list EVERY remaining obligation.

This is a partial-obstruction certificate, not a claim of SL8 G-invariance.
It checks saved exact integer CSR matrices and original selected minors
independently of their sparse column rank computation. The complete list
of 68 inputs comes from the exhaustive flag-support iteration.
"""
from collections import Counter, defaultdict
import hashlib
import json
from pathlib import Path
from time import monotonic
import numpy as np
from certify_flag_positive_hh import determinant

ROOT=Path(__file__).resolve().parent
def sha(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()
def key(record):
    return tuple(record['highest_weight']),record['r'],record['s']

def load_csr(path):
    with np.load(path,allow_pickle=False) as z:
        shape=tuple(map(int,z['shape']))
        ptr=z['indptr'].copy();indices=z['indices'].copy();values=z['data'].copy()
    assert len(ptr)==shape[0]+1 and int(ptr[0])==0 and int(ptr[-1])==len(values)==len(indices)
    assert all(int(ptr[i])<=int(ptr[i+1]) for i in range(shape[0]))
    rows=[]
    for i in range(shape[0]):
        lo,hi=int(ptr[i]),int(ptr[i+1])
        ii=list(map(int,indices[lo:hi]));vv=list(map(int,values[lo:hi]))
        assert ii==sorted(set(ii)) and all(0<=j<shape[1] for j in ii)
        assert all(vv)
        rows.append(dict(zip(ii,vv)))
    return shape,rows

def exact_zero_composition(outgoing,incoming):
    shape_out,rows_out=outgoing;shape_in,rows_in=incoming
    assert shape_out[1]==shape_in[0]
    products=0
    for row in rows_out:
        result=defaultdict(int)
        for middle,c in row.items():
            for j,v in rows_in[middle].items():
                result[j]+=c*v;products+=1
        assert not any(result.values()),'Nonzero exact integer composition'
    return products

def verify_record(path,obligations):
    record=json.loads(path.read_text())
    k=(tuple(record['highest_weight_parameter']),record['r'],record['s'])
    assert k in obligations and record['n']==6 and record['positive_HH_degree']==2
    assert record['status']=='CERTIFIED_VANISHING' and record['rational_cohomology_vanishes']
    assert record['cohomological_degree']==record['r']+record['s']-2
    for name,digest in record['source_sha256'].items():assert sha(ROOT/name)==digest
    assert sha(ROOT/record['operator_cache'])==record['operator_cache_sha256']
    audit_path=ROOT/record['operator_audit_path']
    assert sha(audit_path)==record['operator_audit_sha256']
    audit=json.loads(audit_path.read_text())
    assert audit['passed'] and not audit['failures']
    assert audit['n']==6 and audit['lambda_e_coordinates']==list(k[0])
    assert audit['available_maps']==audit['total_edges'] and audit['incomplete_diamonds']==0
    assert audit['operator_cache_sha256']==record['operator_cache_sha256']
    assert not audit['coefficient_denominator_primes']
    assert sha(ROOT/record['basis_artifact']['path'])==record['basis_artifact']['sha256']
    minors=[];loaded={}
    for name in ['incoming','outgoing']:
        differential=record['differentials'][name]
        art=differential['artifact'];p=ROOT/art['path']
        assert sha(p)==art['sha256']
        shape,rows=load_csr(p);loaded[name]=(shape,rows)
        assert list(shape)==art['shape']
        witness=differential['original_minor'];prime=witness['prime']
        assert prime==1009
        rr=witness['original_rows'];cc=witness['original_columns']
        rank=differential['modular_rank']
        assert len(rr)==len(set(rr))==len(cc)==len(set(cc))==rank==witness['minor_size']
        assert all(0<=i<shape[0] for i in rr) and all(0<=j<shape[1] for j in cc)
        selected=np.array([[rows[i].get(j,0)%prime for j in cc] for i in rr],dtype=np.int64).reshape(rank,rank)
        det=determinant(selected,prime)
        assert det==witness['determinant_mod_p'] and det
        minors.append({'map':name,'rank_lower_bound':rank,'minor_determinant_mod_1009':det})
    left,right=loaded['outgoing'],loaded['incoming']
    dimensions=[right[0][1],right[0][0],left[0][0]]
    assert dimensions==record['chain_dimensions']
    products=exact_zero_composition(left,right)
    assert products>=0
    ranks=[m['rank_lower_bound'] for m in minors]
    assert sum(ranks)==dimensions[1]
    return k,{'n':6,'highest_weight':list(k[0]),'r':k[1],'s':k[2],
        'chain_dimensions':dimensions,'ranks':ranks,'cohomology_over_Q':0,
        'independent_integer_composition_check':True,'minor_certificates':minors,
        'record_file':path.name,'record_sha256':sha(path)}

def main():
    start=monotonic()
    target_path=ROOT/'flag_induction_support_v1_checks.json'
    targets=json.loads(target_path.read_text())
    assert sha(ROOT/targets['support_certificate'])==targets['support_certificate_sha256']
    for name,digest in targets['source_sha256'].items():assert sha(ROOT/name)==digest
    obligations={key(r):r for r in targets['n6_positive_HH_checks_for_M8']}
    assert len(obligations)==68==targets['n6_check_count_up_to_r_s_exchange']
    lower=json.loads((ROOT/'FLAG_INDUCTION_SL7_CERTIFICATE.json').read_text())
    assert lower['status']=='PASS' and lower['computational_inputs_fully_discharged']
    for name,digest in lower['source_sha256'].items():assert sha(ROOT/name)==digest
    passed={}
    for path in sorted(ROOT.glob('flag_audit_sl6_*_r*_s*.json')):
        k,result=verify_record(path,obligations)
        assert k not in passed
        passed[k]=result
        print('PASS',result['highest_weight'],result['r'],result['s'],
              result['chain_dimensions'],result['ranks'],flush=True)
    remaining=[obligations[k] for k in sorted(obligations) if k not in passed]
    families=[]
    for lam in sorted({k[0] for k in obligations},reverse=True):
        total=sum(k[0]==lam for k in obligations)
        done=sum(k[0]==lam for k in passed)
        families.append({'highest_weight':list(lam),'total':total,'verified':done,'remaining':total-done})
    result={'status':'PARTIAL_CERTIFICATE','target':'SL8 G-invariance via the flag-induction criterion',
        'SL8_equality_proved':not remaining,
        'total_positive_HH_multiplicity_obligations':len(obligations),
        'verified_positive_HH_multiplicity_obligations':len(passed),
        'remaining_positive_HH_multiplicity_obligations':len(remaining),
        'families':families,'verified_cases':list(passed.values()),'remaining_cases':remaining,
        'unresolved_entries_are_support_candidates_not_nonzero_cohomology':True,
        'source_sha256':{f:sha(ROOT/f) for f in ['verify_sl8_flag_obstructions.py',
            'certify_flag_positive_hh.py','flag_induction_support_v1_checks.json',
            'FLAG_INDUCTION_SL7_CERTIFICATE.json']},
        'seconds':round(monotonic()-start,3)}
    (ROOT/'SL8_FLAG_OBSTRUCTIONS_STATUS.json').write_text(json.dumps(result,indent=2)+'\n')
    lines=['SL8 flag-induction obstruction status: PARTIAL',
        f"Verified {len(passed)} of {len(obligations)} positive-Hochschild multiplicity obligations; {len(remaining)} remain.",
        'The full SL8 equality is not proved by this certificate.',
        '', 'highest weight | total | verified | remaining']
    for family in families:
        lines.append(f"{family['highest_weight']} | {family['total']} | {family['verified']} | {family['remaining']}")
    lines+=['','n r s | previous middle next | rank_in rank_out']
    for case in passed.values():
        lines.append(f"6 {case['r']} {case['s']} | {case['chain_dimensions']} | {case['ranks']}")
    (ROOT/'SL8_FLAG_OBSTRUCTIONS_STATUS.txt').write_text('\n'.join(lines)+'\n')
    print('VERIFIED',len(passed),'REMAINING',len(remaining),'seconds',result['seconds'],flush=True)

if __name__=='__main__':main()
