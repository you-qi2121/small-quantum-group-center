"""Check completed saved SL8 evidence; this is not a numerical BGG replay."""
from collections import Counter
from pathlib import Path
import hashlib
import json
import zipfile

ROOT=Path(__file__).resolve().parents[2]
EVIDENCE=ROOT/'data/verification/sl8'

def verify():
    cert=json.loads((EVIDENCE/'FLAG_INDUCTION_SL8_CERTIFICATE.json').read_bytes())
    inventory=json.loads((EVIDENCE/'SOURCE_INVENTORY.json').read_bytes())
    assert cert['status']=='PASS' and cert['SL8_equality_proved']
    assert cert['computational_inputs_fully_discharged']
    assert cert['required_rank_six_HH2_obligations']==cert['verified_rank_six_HH2_obligations']==68
    assert not cert['unresolved'] and not cert['rejected']
    assert cert['certified_type_A_sizes']==list(range(2,9))
    with zipfile.ZipFile(ROOT/'downloads/sl8-proof-source.zip') as z:
        def raw(name): return z.read('typeA_z0_sl8/'+name)
        def data(name): return json.loads(raw(name))
        def bound(name,digest): assert hashlib.sha256(raw(name)).hexdigest()==digest,name
        assert raw('FLAG_INDUCTION_SL8_CERTIFICATE.json')==(EVIDENCE/'FLAG_INDUCTION_SL8_CERTIFICATE.json').read_bytes()
        for name,digest in inventory['files'].items(): bound(name,digest)
        for name,digest in cert['source_sha256'].items(): bound(name,digest)
        support_ref=cert['support_propagation']
        bound(support_ref['path'],support_ref['sha256'])
        support=data(support_ref['path'])
        assert support['status']=='PASS' and not support['conditional']
        assert support['zero_degree_only_trivial'] and support['SL8_equality_proved_by_this_call']
        assert support['rank_six_HH2_input_count']==68 and support['zero_degree_bidegree_count']==435
        targets=data('flag_induction_support_v1_checks.json')['n6_positive_HH_checks_for_M8']
        def key(r): return tuple(r['highest_weight']),r['r'],r['s']
        expected={key(r) for r in targets}
        actual={key(r) for r in cert['cases']}
        assert len(cert['cases'])==len(actual)==68 and actual==expected
        families=Counter(str(tuple(r['highest_weight'])) for r in cert['cases'])
        assert dict(families)==cert['verified_family_counts']
        methods=Counter()
        for case in cert['cases']:
            assert case['verified']
            bound(case['certificate'],case['certificate_sha256'])
            record=data(case['certificate'])
            assert record['status']=='CERTIFIED_VANISHING' and record['rational_cohomology_vanishes']
            assert (tuple(record['highest_weight_parameter']),record['r'],record['s'])==key(case)
            assert case['incoming']['rank']+case['outgoing']['rank']==case['chain_dimensions'][1]
            for direction in ['incoming','outgoing']:
                value=case[direction]
                if 'determinant_mod_p' not in value: continue
                assert 0<value['determinant_mod_p']<value['prime']
                differential=record['differentials'][direction]
                witness=differential['original_minor']
                assert value['rank']==witness['minor_size']
                assert value['prime']==witness['prime']
                assert value['determinant_mod_p']==witness['determinant_mod_p']
                assert value['original_matrix_sha256']==differential['artifact']['sha256']
            methods[case['verification_method']]+=1
        assert sorted(methods.values())==[33,35]
        fresh=cert['parallel_fresh_case_checks']
        bound(fresh['path'],fresh['sha256'])
    result={'status':'PASS','scope':'Saved complete certificate, all 68 case bindings, rank arithmetic, support receipt and source inventory. Numerical determinants and BGG matrices are not recomputed by this evidence check.',
            'verified_cases':68,'SL8_equality_proved_in_saved_certificate':True}
    print(json.dumps(result,indent=2))
    return result

if __name__=='__main__': verify()
