"""D4 weight-space replay with sparse products and compiled elimination."""
from pathlib import Path
import subprocess
import sys
from time import monotonic
import d4_weight_bgg
from d4_sparse_bgg import SparseCalculation

BINARY = Path(__file__).with_name('d4_elimination')
sage_rank = d4_weight_bgg.reduced_rank


def native_rank(operator, prime=None):
    nr,nc = operator.dimensions()
    if min(nr,nc) == 0:
        return 0
    entries = operator.dict()
    start = monotonic()
    lines = [f'{nr} {nc} {len(entries)}\n']
    lines.extend(f'{i} {j} {int(a) if prime is None else int(a)%prime}\n'
                 for (i,j),a in entries.items())
    del entries
    result = subprocess.run([str(BINARY.resolve()),str(prime or 0)],
                            input=''.join(lines).encode(),stdout=subprocess.PIPE)
    if result.returncode != 0:
        print('NATIVE FALLBACK',nr,nc,prime,result.returncode,flush=True)
        return sage_rank(operator,prime)
    rank = int(result.stdout)
    assert 0 <= rank <= min(nr,nc)
    print('NATIVE RANK',nr,nc,prime,rank,round(monotonic()-start,2),flush=True)
    return rank


if __name__ == '__main__':
    d4_weight_bgg.BGGCalculation = SparseCalculation
    d4_weight_bgg.reduced_rank = native_rank
    d4_weight_bgg.main()
