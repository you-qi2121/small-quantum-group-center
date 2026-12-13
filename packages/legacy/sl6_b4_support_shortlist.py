#!/usr/bin/env python3
"""Exploratory exact SL6 b=4 candidate shortlist, a=4,...,11.

No matrices or cohomology are computed. The candidate list is exhaustive for
the indicated center-degree terms by complete dominant inversion of the
exact T-character, but survival of this test does not assert occurrence.
"""

import json
from pathlib import Path
from time import monotonic

from typeA_support_audit import TypeACharacters, brute_force_controls


def main():
    start = monotonic()
    model = TypeACharacters(6,4)
    data = {'n':6,'b':4,'a_range':[4,11],
            'status':'exploratory support shortlist; no differential calculation',
            'arithmetic':'exact integer character multiplicities',
            'controls':brute_force_controls(),'rows':[]}
    lines = [data['controls']]
    all_types = {}
    for a in range(4,12):
        row = model.audit(a,4)
        data['rows'].append(row)
        line = 'a=%d, degree=%d, candidates=%d' % (a,a-4,len(row['candidates']))
        print(line,flush=True)
        lines.append(line)
        for c in row['candidates']:
            label = tuple(c['dynkin_labels'])
            all_types.setdefault(label,{'highest_weight_e':c['highest_weight_e'],
                                        'dynkin_labels':list(label),'slots':[]})
            dims = c['chain_dimensions']
            local = [dims.get(str(a-5),0),dims.get(str(a-4),0),dims.get(str(a-3),0)]
            all_types[label]['slots'].append({'a':a,'local_chain_dimensions':local})
            line = '  labels=%s, local=[%s], chi=%d' % (
                c['dynkin_labels'],','.join(map(str,local)),c['euler_characteristic'])
            print(line,flush=True)
            lines.append(line)
    data['type_shortlist'] = [all_types[k] for k in sorted(all_types)]
    data['elapsed_seconds'] = monotonic()-start
    Path('sl6_b4_support_shortlist.json').write_text(json.dumps(data,indent=2)+'\n')
    Path('sl6_b4_support_shortlist.txt').write_text('\n'.join(lines)+'\n')
    print('Saved exploratory shortlist; %d total types, %.3f seconds' %
          (len(all_types),data['elapsed_seconds']))


if __name__ == '__main__':
    main()
