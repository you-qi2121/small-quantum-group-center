#!/usr/bin/env python3
"""SL6 flag induction using only the two rank-four BGG checks.

Does not change the shared support engine, its M7/M8 results, or any source
certificates. In particular the rank-five k=2, 2theta support is retained.
"""
import json
from pathlib import Path
from time import monotonic

import flag_induction_support_v1 as engine


def main():
    started = monotonic()
    state = {(0,(0,)):{(0,0)}}
    stages = []
    for n in range(2,7):
        state,stage = engine.advance(state,n,6)
        stage['support_before_conditional_removal'] = engine.encode(state)
        stage['exclusion_candidates_before_conditional_removal'] = engine.excluded_candidates(state,n)
        stage['conditional_removals'] = engine.apply_conditional_removals(state,n) if n == 4 else []
        stage['after_conditional_removal'] = engine.summarize(state)
        engine.validate_state(state,n,stage['K_n'])
        stages.append(stage)
        print('n=%d K=%d pairs=%d -> %d' % (n,stage['K_n'],
              stage['after_duality_before_conditional_removal']['pair_count'],
              stage['after_conditional_removal']['pair_count']),flush=True)
    n5 = next(stage for stage in stages if stage['n']==5)
    theta2 = next(record for record in n5['support_before_conditional_removal']
                  if record['k']==2 and record['highest_weight']==(2,0,0,0,-2))
    assert not n5['conditional_removals'] and theta2['bidegrees']
    assert set(state) == {(0,(0,0,0,0,0,0))}
    source_dir = Path(__file__).resolve().parent
    data = {
        'M':6,'version':1,
        'conditional_removals_allowed_only_at_size':4,
        'rank4_required_bidegrees_up_to_exchange':engine.ASSUMED_BIDEGREES[4],
        'rank5_k2_2theta_retained_bidegrees':theta2['bidegrees'],
        'rank5_BGG_checks_used':False,
        'negative_k_retained':True,
        'stages':stages,
        'pair_counts_before_BGG_at_each_size':[
            stage['after_duality_before_conditional_removal']['pair_count'] for stage in stages],
        'final_support':engine.encode(state),
        'only_trivial_degree_zero_label_remains':True,
        'BGG_ranks_computed_by_this_script':False,
        'source_sha256':{name:engine.digest(source_dir/name) for name in
                         (Path(__file__).name,'flag_induction_support_v1.py',
                          'type_A_flag_induction_source.txt')},
        'elapsed_seconds':monotonic()-started,
    }
    output = source_dir/'flag_induction_sl6_rank4_only_v1.json'
    output.write_text(json.dumps(data,separators=(',',':'))+'\n')
    print('Pair counts',data['pair_counts_before_BGG_at_each_size'])
    print('Rank-five 2theta kept in',len(theta2['bidegrees']),'ordered bidegrees')
    print('Final source',data['final_support'])
    print('Output',output.name,'SHA256',engine.digest(output))


if __name__ == '__main__':
    main()
