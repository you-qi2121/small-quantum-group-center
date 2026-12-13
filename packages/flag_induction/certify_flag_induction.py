#!/usr/bin/env python3
"""Certify the finite computational implication z_0=z_0^G through SL7.

The mathematical premises are the flag-projection lemma, its functorial
duality, and the published Hochschild/sheaf comparison, proved/reviewed in
FLAG_INDUCTION_THEORY_AUDIT.md. This program links the complete independent
Pieri enumeration to the actual BGG matrix certificates, so no listed BGG
removal remains a numerical assumption.
"""
import contextlib
import hashlib
import io
import json
from pathlib import Path
from time import monotonic

import certify_flag_positive_hh as minors
import flag_induction_support_v1 as support

ROOT=Path(__file__).resolve().parent

def sha(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()

def main():
    started=monotonic()
    minors.main()
    bgg=json.loads((ROOT/'FLAG_POSITIVE_HH_CERTIFICATE.json').read_text())
    assert bgg['status']=='PASS' and bgg['number_of_cases']==13
    certified={}
    for case in bgg['cases']:
        assert case['cohomology_over_Q']==0
        certified.setdefault(case['n'],set()).add((case['r'],case['s']))
    for n,bidegrees in support.ASSUMED_BIDEGREES.items():
        assert certified[n]==set(bidegrees),('undischarged or extra BGG input',n)
    controls=support.controls()
    run=support.run(7,True)
    assert run['source_note_pair_counts_reproduced']
    rank_records=[]
    exclusions=[]
    for stage in run['stages']:
        n=stage['n']
        for removal in stage['conditional_removals']:
            assert removal['highest_weight']==(2,)+(0,)*(n-2)+(-2,)
            assert not removal['remaining_unlisted_bidegrees']
            needed={tuple(sorted(pair)) for pair in removal['actually_removed_bidegrees']}
            assert needed <= certified[n]
        degree_zero=[x for x in stage['support_before_conditional_removal'] if x['k']==0]
        assert len(degree_zero)==1 and not any(degree_zero[0]['highest_weight'])
        rank_records.append({'m':n,'zero_degree_highest_weights':[[0]*n],
            'number_of_possible_zero_degree_bidegrees':len(degree_zero[0]['bidegrees']),
            'all_zero_degree_constituents_trivial':True})
        if n<=5:
            assert stage['K_n']>=n
            assert not stage['exclusion_candidates_after_conditional_removal']
            exclusions.append({'n':n,'cutoff':stage['K_n'],
                'all_Theorem_3_1_exclusions_certified':True})
    assert not run['final_k0_nontrivial_candidates']
    inputs={name:sha(ROOT/name) for name in ['certify_flag_induction.py',
        'flag_induction_support_v1.py','certify_flag_positive_hh.py',
        'FLAG_POSITIVE_HH_CERTIFICATE.json','type_A_flag_induction_source.txt']}
    result={'status':'PASS','certified_type_A_sizes':list(range(2,8)),
        'statement':'Every constituent of E_m^0 is trivial, hence z_0=z_0^G for SL_m, 2<=m<=7, under the stated geometric comparison and root-of-unity hypotheses.',
        'root_of_unity_hypotheses':'q has odd order ell>m and gcd(ell,m)=1',
        'computational_inputs_fully_discharged':True,
        'number_of_actual_BGG_multiplicity_cases':13,
        'pair_counts_before_BGG_removal':run['pair_counts_before_BGG_at_each_size'],
        'rank_records':rank_records,'positive_degree_exclusions':exclusions,
        'Pieri_controls':controls,
        'negative_k_retained':run['negative_k_retained'],
        'source_sha256':inputs,
        'SL8_equality_proved':False,
        'normality_consequence':'Using the manuscript Corollary 5.2, the reduced isospectral commuting variety is normal for these sizes; this consequence uses the manuscript identification.',
        'seconds':round(monotonic()-started,3)}
    (ROOT/'FLAG_INDUCTION_SL7_CERTIFICATE.json').write_text(json.dumps(result,indent=2)+'\n')
    lines=['Flag-induction certificate: PASS',
        'z_0 = z_0^G for SL_m, 2 <= m <= 7, under the stated hypotheses.',
        'All 13 BGG inputs are certified by two original-matrix minors per case.',
        'Pieri/BWB support is independently regenerated from rank one.',
        'Pair counts before each BGG removal: '+str(result['pair_counts_before_BGG_removal']),
        'No negative-k state is discarded by the enumeration.',
        'SL8 remains unproved by this certificate.',
        'Mathematical premises: see FLAG_INDUCTION_THEORY_AUDIT.md.',
        f"Elapsed seconds: {result['seconds']}"]
    (ROOT/'FLAG_INDUCTION_SL7_CERTIFICATE.txt').write_text('\n'.join(lines)+'\n')
    print('\n'.join(lines),flush=True)

if __name__=='__main__':main()
