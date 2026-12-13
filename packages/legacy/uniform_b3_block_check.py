#!/usr/bin/env python3
"""Independent exhaustive finite check of the uniform b=3 proof's block lemma.

This uses only partitions of 3 and all positive-root subsets on <=3 vertices.
It does not assume the proof's table. It also independently enumerates all
multisets of three joining roots to enforce the exterior distinctness rule.
No BGG differential is computed.
"""

from collections import Counter
from itertools import combinations_with_replacement
import json
from pathlib import Path


PARTITIONS = ((3,), (2,1), (1,1,1))


def blocks(partition):
    n = len(partition)
    roots = [(i,j) for i in range(n) for j in range(i+1,n)]
    ans = []
    for mask in range(1 << len(roots)):
        subset = [r for k,r in enumerate(roots) if mask & (1 << k)]
        u = list(partition)
        for i,j in subset:
            u[i] += 1
            u[j] -= 1
        if min(u) >= 0:
            ans.append({'subset':[list(r) for r in subset],
                        'counts':u, 'size':len(subset)})
    return ans


def main():
    block_data = {P:blocks(P) for P in PARTITIONS}
    assert [len(block_data[P]) for P in PARTITIONS] == [1,2,6]
    assert [max(row['size'] for row in block_data[P]) for P in PARTITIONS] == [0,1,2]
    survivors = []
    case_counts = Counter()
    examined = 0
    for P in PARTITIONS:
        for Q in PARTITIONS:
            grid = [(i,j) for i in range(len(P)) for j in range(len(Q))]
            for word in combinations_with_replacement(grid,3):
                rows = [0]*len(P)
                cols = [0]*len(Q)
                for i,j in word:
                    rows[i] += 1
                    cols[j] += 1
                distinct = len(set(word))
                for left in block_data[P]:
                    if rows != left['counts']:
                        continue
                    for right in block_data[Q]:
                        if cols != right['counts']:
                            continue
                        examined += 1
                        size = left['size']+right['size']
                        for s in range(4):
                            # A multiset of three roots can supply an exterior
                            # factor of size 3-s exactly when it has that many
                            # distinct members; the remainder is symmetric.
                            # The exact subset identity also forces this
                            # difference to be an even nonnegative integer.
                            if distinct < 3-s or size < 3+s or (size-3-s) % 2:
                                continue
                            assert P == Q == (1,1,1)
                            assert s in (0,1)
                            assert size == 3+s
                            if s == 0:
                                assert sorted([left['size'],right['size']]) == [1,2]
                            else:
                                assert left['size'] == right['size'] == 2
                                assert rows != [3,0,0] or cols != [3,0,0]
                            rec = {'positive_partition':P,'negative_partition':Q,
                                   's':s,'left_subset':left['subset'],
                                   'right_subset':right['subset'],
                                   'joining_roots':word,'total_subset_size':size,
                                   'number_of_distinct_joining_roots':distinct}
                            survivors.append(rec)
                            case_counts[s] += 1
    result = {
        'arithmetic':'exact finite exhaustive enumeration',
        'block_tables':[{'partition':P,'possibilities':block_data[P]} for P in PARTITIONS],
        'compatible_block_and_root_multiset_cases':examined,
        'survivors_by_s':dict(case_counts),
        'survivors':survivors,
        'result':'PASS: only fully split mass3, with s=0 or1; all extra restrictions verified',
        'scope':'checks necessary conditions from the proof; does not construct BGG classes',
    }
    Path('uniform_b3_block_check.json').write_text(json.dumps(result,indent=2)+'\n')
    print(result['result'])
    print('Block case counts:',[len(block_data[P]) for P in PARTITIONS])
    print('Compatible block/root cases:',examined)
    print('Survivors by s:',dict(case_counts))
    print('Saved uniform_b3_block_check.json')


if __name__ == '__main__':
    main()
