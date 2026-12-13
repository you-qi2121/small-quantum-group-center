#!/usr/bin/env python3
"""Verify SL6 G-invariance using only the TWO rank-four positive-HH inputs.

This proof does not require the eleven rank-five inputs used for SL7.
Run from the project directory: python3 verify_sl6_flag_induction.py
"""
import hashlib
import json
from pathlib import Path
from time import monotonic
import certify_flag_positive_hh as minors
import flag_induction_support_v1 as support

ROOT=Path(__file__).resolve().parent
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()

def main():
    start=monotonic()
    minors.main(only_sizes={4},output_stem='FLAG_SL6_BGG_INPUTS')
    bgg=json.loads((ROOT/'FLAG_SL6_BGG_INPUTS.json').read_text())
    assert bgg['status']=='PASS' and bgg['number_of_cases']==2
    assert {(r['n'],r['r'],r['s']) for r in bgg['cases']}=={(4,3,3),(4,3,4)}
    saved=support.ASSUMED_BIDEGREES
    support.ASSUMED_BIDEGREES={4:((3,3),(3,4))}
    try:
        controls=support.controls()
        run=support.run(6,True)
    finally:support.ASSUMED_BIDEGREES=saved
    assert not run['final_k0_nontrivial_candidates']
    for stage in run['stages']:
        if stage['n']<=4:
            assert stage['K_n']>=stage['n']
            assert not stage['exclusion_candidates_after_conditional_removal']
        for removal in stage['conditional_removals']:
            assert stage['n']==4 and not removal['remaining_unlisted_bidegrees']
    result={'status':'PASS','m':6,'all_zero_degree_constituents_trivial':True,
        'statement':'z_0=z_0^G for SL6 under the standard root-of-unity hypotheses.',
        'actual_BGG_inputs':[[4,3,3],[4,3,4]],
        'uses_rank_five_BGG_input':False,
        'mathematical_premises':'Flag-projection lemma and duality; published Hochschild/sheaf comparison.',
        'pair_counts_before_BGG_removal':run['pair_counts_before_BGG_at_each_size'],
        'Pieri_controls':controls,
        'source_sha256':{f:sha(ROOT/f) for f in ['verify_sl6_flag_induction.py',
            'certify_flag_positive_hh.py','flag_induction_support_v1.py','FLAG_SL6_BGG_INPUTS.json']},
        'seconds':round(monotonic()-start,3)}
    (ROOT/'FLAG_INDUCTION_SL6_CERTIFICATE.json').write_text(json.dumps(result,indent=2)+'\n')
    (ROOT/'FLAG_INDUCTION_SL6_CERTIFICATE.txt').write_text(
        'SL6 flag-induction certificate: PASS\n'
        'Only two positive-Hochschild BGG inputs at rank four are required.\n'
        'Matrices in the F convention: 3 by 6, rank 3; 4 by 26, rank 4.\n'
        'The following differentials have zero target.\n'
        'No rank-five BGG input is used.\n'
        f"Pieri pair counts: {result['pair_counts_before_BGG_removal']}\n")
    print(json.dumps(result,indent=2),flush=True)

if __name__=='__main__':main()
