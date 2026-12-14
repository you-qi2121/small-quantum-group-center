"""D4 BGG rank after eliminating the known incoming image."""
from pathlib import Path
import subprocess

from d4_native_bgg import native_rank
from d4_sparse_bgg import SparseCalculation
import d4_weight_bgg

ROOT = Path(__file__).parent
PRIME = 1000003



def pivot_rows(operator, prime=PRIME):
    nr,nc = operator.dimensions()
    if min(nr,nc)==0:
        return ()
    entries = operator.dict()
    lines = [f'{nr} {nc} {len(entries)}\n']
    lines.extend(f'{i} {j} {int(a)%prime}\n' for (i,j),a in entries.items())
    result = subprocess.run([str(ROOT/'d4_elimination'),str(prime),'rows'],
                            input=''.join(lines).encode(),stdout=subprocess.PIPE,check=True)
    rank,*rows = map(int,result.stdout.split())
    assert rank == len(rows) == len(set(rows))
    assert all(0 <= r < nr for r in rows)
    return tuple(rows)


class QuotientCalculation(SparseCalculation):
    def component(self, q, highest, degree, check, lower=None):
        orbit,incoming,outgoing = self.component_differentials(q,highest,degree)
        d=incoming.nrows()
        if check:
            assert (outgoing * incoming).is_zero(), (highest,degree)
        exact = 0
        for step in range(degree):
            exact = sum(q.character[orbit[w]] for w in self.bgg.column[step])-exact
            assert exact>=0
        print('DIFFERENTIALS',highest,d,incoming.dimensions(),outgoing.dimensions(),
              'INCOMING EXACT',exact,flush=True)
        if exact:
            rows=pivot_rows(incoming)
            assert len(rows)==exact,(len(rows),exact)
            pivots=set(rows)
            outgoing=outgoing.matrix_from_columns([k for k in range(d) if k not in pivots])
        mod=native_rank(outgoing,PRIME)
        upper=d-exact-mod
        print('UPPER',highest,d,exact,mod,upper,flush=True)
        assert upper >= (lower or 0)
        if lower is not None and lower==upper:
            return upper,d,(exact,mod),f'modular equality at {PRIME}'
        if getattr(self,'bounds_only',False):
            return upper,d,(exact,mod),f'modular upper bound at {PRIME}'
        # Integer rank on a complement to the incoming image.
        rank=native_rank(outgoing)
        assert rank >= mod
        h=d-exact-rank
        assert h >= (lower or 0)
        return h,d,(exact,rank),'integer'


if __name__ == '__main__':
    d4_weight_bgg.BGGCalculation = QuotientCalculation
    d4_weight_bgg.main()
