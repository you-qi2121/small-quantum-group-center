#!/usr/bin/env python3
"""Exact SL6 b=3 support, including a=b and beyond the Lefschetz half.

Records the full BGG chain dimensions for every highest-weight candidate
whose term in degree a-3 is nonzero. It computes no differential.
"""

import json
from pathlib import Path
from time import monotonic

from typeA_support_audit import TypeACharacters, brute_force_controls


def main():
    start = monotonic()
    model = TypeACharacters(6,3)
    data = {
        'n':6,
        'b':3,
        'arithmetic':'exact Python integers',
        'scope':'all a=3,...,15; includes diagonal and both Lefschetz halves',
        'criterion':'support test only; candidate does not imply cohomology',
        'controls':brute_force_controls(),
        'rows':[],
    }
    lines = [data['controls']]
    for a in range(3,16):
        row = model.audit(a,3)
        data['rows'].append(row)
        line = 'a=%d, target degree=%d, module dimension=%d' % (
            a,a-3,row['total_module_dimension'])
        lines.append(line)
        print(line,flush=True)
        for c in row['candidates']:
            line = '  labels=%s target_dim=%d chains=%s chi=%d' % (
                c['dynkin_labels'],c['target_chain_dimension'],
                c['chain_dimensions'],c['euler_characteristic'])
            lines.append(line)
            print(line,flush=True)
    data['elapsed_seconds'] = monotonic()-start
    Path('sl6_b3_full_support.json').write_text(json.dumps(data,indent=2)+'\n')
    Path('sl6_b3_full_support.txt').write_text('\n'.join(lines)+'\n')
    print('Saved sl6_b3_full_support.json/.txt; %.3f seconds' % data['elapsed_seconds'])


if __name__ == '__main__':
    main()
