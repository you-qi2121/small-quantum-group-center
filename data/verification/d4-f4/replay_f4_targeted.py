"""Replay selected F4 weights, using exact incoming ranks and only d_out."""
import argparse
from collections import defaultdict
from heapq import heappop, heappush
from math import prod
import json
from time import monotonic

import d4_weight_bgg as wb
from d4_native_bgg import native_rank
from f4_pbw import PBW, Polynomial, divide
from f4_vector_action import VectorWeightQuotient
from replay_rank_four_weights import RankFourCalculation
from verify_d4_f4_edges import CARTAN, f4_chain_dimensions, f4_weight_data, f4_candidates


class PlannedMaps(wb.ExactMapSolver):
    def diamond_costs(self, cycles):
        for a, _, d, _ in cycles:
            height = int(sum(self.action_dic[a] - self.action_dic[d]))
            yield [(height, height**3)] * 4

    def needed(self, degree, required):
        waiting = defaultdict(list)
        plans = []
        cycles = [cycle[:4] for cycle in self.BGG.cycles]
        for (a,b,d,e), costs in zip(cycles, self.diamond_costs(cycles)):
            edges = ((a,b),(b,d),(a,e),(e,d))
            for idx,edge in enumerate(edges):
                if edge in self.maps:
                    continue
                prerequisites = tuple(dep for k,dep in enumerate(edges) if k!=idx)
                p = len(plans)
                plans.append((costs[idx],idx,edges,prerequisites))
                for dep in prerequisites:
                    waiting[dep].append(p)
        queue = [(0,0,edge,-1) for edge in sorted(self.maps)]
        best = {}
        active = set(required)
        scores = {}
        while active and queue:
            max_cost,total,edge,p = heappop(queue)
            if edge in scores:
                continue
            active.discard(edge)
            scores[edge]=(max_cost,total)
            best[edge]=p
            for num in waiting[edge]:
                (peak, work),idx,edges,dependencies=plans[num]
                if edges[idx] in scores or not all(dep in scores for dep in dependencies):
                    continue
                heappush(queue,(max(peak,*(scores[dep][0] for dep in dependencies)),
                               work+sum(scores[dep][1] for dep in dependencies),
                               edges[idx],num))
        assert not active,active

        def evaluate(edge):
            if edge not in self.maps:
                _,idx,edges,_=plans[best[edge]]
                other = 2 if idx<2 else 0
                denominator = evaluate(edges[idx ^ 1])
                numerator = evaluate(edges[other+1])*evaluate(edges[other])
                self._solve_problem({'known_LHS':denominator,'RHS':numerator,'edge':edge,
                                     'side':'left' if idx%2==0 else 'right'})
            return self.maps[edge]

        for edge in sorted(required):
            evaluate(edge)
        return self.maps


class FastPlannedMaps(PlannedMaps):
    def __init__(self, bgg, weight_set, highest):
        super().__init__(bgg, weight_set, highest)
        if not hasattr(bgg, "_fast_pbw"):
            bgg._fast_pbw = PBW(bgg, self.root_order)
            bgg._fast_pbw_maps = {}
        self.pbw = bgg._fast_pbw
        if highest not in bgg._fast_pbw_maps:
            bgg._fast_pbw_maps[highest] = {
                edge: Polynomial(self.pbw, {
                    bytes(self.pbw.index[root] for root in monomial.to_word_list()): int(a)
                    for monomial, a in polynomial.monomial_coefficients().items()
                }) for edge, polynomial in self.maps.items()
            }
        self.maps = bgg._fast_pbw_maps[highest]

    def _solve_problem(self, problem):
        self.maps[problem["edge"]] = divide(self.pbw, problem)


class PartitionPlannedMaps(FastPlannedMaps):
    def diamond_costs(self, cycles):
        from numpy import zeros

        def weight(src, dst):
            return tuple(map(int, self.action_dic[src] - self.action_dic[dst]))

        diameters = [weight(a, d) for a, _, d, _ in cycles]
        shape = tuple(max(axis) + 1 for axis in zip(*diameters))
        # Cap the optional float64 cost table at 160 MB. The original
        # height-based planner remains available for larger weights.
        if prod(shape) > 20_000_000:
            yield from super().diamond_costs(cycles)
            return
        counts = zeros(shape)
        counts[(0,) * 4] = 1
        for root in f4_weight_data()[0]:
            axis = next(i for i, step in enumerate(root) if step)
            step = root[axis]
            target = [slice(offset, None) for offset in root]
            source = [slice(0, -offset if offset else None) for offset in root]
            for level in range(step, shape[axis]):
                target[axis] = level
                source[axis] = level - step
                counts[tuple(target)] += counts[tuple(source)]

        for a,b,d,e in cycles:
            sizes = [counts[weight(*edge)] for edge in ((a,b),(b,d),(a,e),(e,d))]
            # The two products estimate the work to form the opposite
            # side of the diamond and divide by the known operator.
            first = sizes[0] * sizes[1] + sizes[2] * sizes[3]
            yield [(first, first)] * 4


class VectorCalculation(RankFourCalculation):
    differential = wb.BGGCalculation.differential


def run(calculation, r, c, highest, modular_only, maps_class=PlannedMaps,
        quotient_class=wb.WeightQuotient):
    i,j=r-c,r+c
    start=monotonic()
    dims=f4_chain_dimensions(r,c,highest)
    exact_in=0
    for value in dims[:-2]:
        exact_in=value-exact_in
        assert exact_in>=0
    q=quotient_class(calculation.bgg,j,-2*r)
    orbit={w:wb.encode(x) for w,x in calculation.weights.get_vertex_weights(highest).items()}
    dimensions={w:q.character[weight] for w,weight in orbit.items()}
    assert dims == [sum(dimensions[w] for w in calculation.bgg.column[t]) for t in range(i+2)]
    edges=calculation.signed_edges(i,dimensions)
    print('PLANNING',r,c,highest,'edges',len(edges),'dims',dims[-3:],flush=True)
    if edges:
        solver=maps_class(calculation.bgg,calculation.weights,highest)
        maps=solver.needed(i,set(edges))
        operators={edge:[(tuple(int(q.factory.root_to_index[root]) for root in word.to_word_list()[::-1]),
                          int(coeff)*calculation.bgg.signs[edge]) for word,coeff in
                         maps[edge].monomial_coefficients().items()] for edge in edges}
        assert all(coefficient in wb.ZZ for edge in edges for coefficient in maps[edge].monomial_coefficients().values())
        print('MAPS READY',r,c,highest,round(monotonic()-start,1),flush=True)
        matrix=calculation.differential(q,orbit,i,edges,operators)
        print('MATRIX READY',r,c,highest,matrix.dimensions(),flush=True)
        actual=native_rank(matrix,1000003 if modular_only else None)
    else:
        actual=0
        modular_only=False
    assert 0<=actual<=min(dims[-2]-exact_in,dims[-1])
    entry=dict(row=r,column=c,weight=highest,chain_dimensions=dims,incoming_rank=exact_in,
               outgoing_rank=actual,multiplicity=dims[-2]-exact_in-actual,
               exact=not modular_only,elapsed=round(monotonic()-start,2))
    print(json.dumps(entry),flush=True)


def main():
    p=argparse.ArgumentParser()
    p.add_argument('cells',nargs='+')
    p.add_argument('--modular-only',action='store_true')
    p.add_argument('--fast-pbw', action='store_true',
                   help='Use cached exact PBW normal ordering for the BGG maps.')
    p.add_argument('--partition-plan', action='store_true',
                   help='Choose exact PBW reconstructions by estimated partition counts.')
    p.add_argument('--weight-vectors', action='store_true',
                   help='Evaluate BGG maps on sparse weight vectors.')
    args=p.parse_args()
    wb.CARTAN=CARTAN['F4']
    wb.RHO=f4_weight_data()[1]
    calculation_class = VectorCalculation if args.weight_vectors else RankFourCalculation
    quotient_class = VectorWeightQuotient if args.weight_vectors else wb.WeightQuotient
    calc = calculation_class('F4', 0)
    maps_class = FastPlannedMaps if args.fast_pbw else PlannedMaps
    if args.partition_plan:
        maps_class = PartitionPlannedMaps
    for coord in args.cells:
        r,c,*w=map(int,coord.split(','))
        for highest in ([tuple(w)] if w else sorted(f4_candidates(r,c),key=lambda w:(not any(w),w))):
            run(calc,r,c,highest,args.modular_only,maps_class,quotient_class)


if __name__=='__main__':
    main()
