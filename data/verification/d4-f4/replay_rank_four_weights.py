"""Replay rank-four cells with exact incoming ranks and modular bounds."""
import argparse
import json
from pathlib import Path
import sys
from time import monotonic

from bggcohomology.bggcomplex import BGGComplex
from bggcohomology.weight_set import WeightSet
import d4_weight_bgg as weight_bgg
from d4_native_bgg import native_rank
from d4_quotient_rank import pivot_rows, PRIME
from d4_sparse_bgg import SparseCalculation
sys.path.insert(0, str(Path(__file__).resolve().parents[3] / 'tools'))
from verify_d4_f4_edges import CARTAN, f4_weight_data


class RankFourCalculation(SparseCalculation):
    def __init__(self, lie_type, exact_limit):
        self.lie_type = lie_type
        self.bgg = BGGComplex(lie_type)
        self.bgg.compute_signs()
        self.weights = WeightSet.from_bgg(self.bgg)
        self.exact_limit = exact_limit

    def component(self, quotient, highest, degree, check, lower=None):
        orbit, incoming, outgoing = self.component_differentials(quotient, highest, degree)
        chain = [sum(quotient.character[orbit[w]] for w in self.bgg.column[t])
                 if t >= 0 else 0 for t in range(-1,degree+2)]
        exact_incoming = 0
        for size in chain[:-2]:
            exact_incoming = size-exact_incoming
            assert exact_incoming >= 0
        d = incoming.nrows()
        assert chain[-3:] == [incoming.ncols(),d,outgoing.nrows()]
        if check:
            assert (outgoing * incoming).is_zero()
        rows = pivot_rows(incoming)
        assert len(rows)==exact_incoming
        pivot_set = set(rows)
        complement = outgoing.matrix_from_columns([k for k in range(d) if k not in pivot_set])
        outgoing_mod = native_rank(complement, PRIME)
        floor = max(lower or 0, d-exact_incoming-outgoing.nrows())
        ceiling = d-exact_incoming-outgoing_mod
        assert floor <= ceiling
        method = f'modular equality at {PRIME}'
        rank = outgoing_mod
        if floor != ceiling and min(complement.dimensions()) <= self.exact_limit:
            rank = native_rank(complement)
            floor = ceiling = d-exact_incoming-rank
            method = 'integer'
        if floor != ceiling:
            method = f'modular upper bound at {PRIME}'
        print('CHAIN', highest, chain[1:], 'BOUNDS', floor, ceiling, flush=True)
        self.traces.append({'weight':highest, 'chain_dimensions':chain[1:],
                            'incoming_rank':exact_incoming,'outgoing_rank':rank,
                            'modular_outgoing_rank':outgoing_mod,'lower':floor,
                            'upper':ceiling,'method':method})
        return ceiling, d, (exact_incoming,rank), method


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('lie_type', choices=CARTAN)
    parser.add_argument('cells', nargs='+')
    parser.add_argument('--weight', type=lambda s: tuple(map(int,s.split(','))))
    parser.add_argument('--without-invariants', action='store_true')
    parser.add_argument('--check', action='store_true')
    parser.add_argument('--exact-limit', type=int, default=6000)
    args = parser.parse_args()
    weight_bgg.CARTAN = CARTAN[args.lie_type]
    if args.lie_type == 'F4':
        weight_bgg.RHO = f4_weight_data()[1]
    problem = RankFourCalculation(args.lie_type,args.exact_limit)
    for coordinate in args.cells:
        row, column = map(int,coordinate.split(','))
        problem.traces = []
        start = monotonic()
        result = problem.cell(row,column,check=args.check,only_weight=args.weight,
                              without_invariants=args.without_invariants)
        result.update(type=args.lie_type, traces=problem.traces, elapsed=round(monotonic()-start,2),
                      all_weights=args.weight is None and not args.without_invariants,
                      exact=all(t['lower']==t['upper'] for t in problem.traces))
        print(json.dumps(result),flush=True)


if __name__ == '__main__':
    main()
