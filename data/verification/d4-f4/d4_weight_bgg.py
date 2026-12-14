"""D4 principal-block BGG using weight spaces of the quotient directly."""
import argparse
from bisect import bisect_left
from collections import Counter, defaultdict, deque
from functools import lru_cache
from itertools import combinations, combinations_with_replacement
import json
from pathlib import Path
import time

from bggcohomology.bggcomplex import BGGComplex
from bggcohomology.compute_maps import BGGMapSolver
from bggcohomology.la_modules import ModuleFactory
from bggcohomology.quantum_center import compute_phi
from bggcohomology.weight_set import WeightSet
from sage.matrix.constructor import matrix
from sage.rings.integer_ring import ZZ
from sage.rings.finite_rings.finite_field_constructor import GF

CARTAN = ((2, -1, 0, 0), (-1, 2, -1, -1), (0, -1, 2, 0), (0, -1, 0, 2))
RADIX = 128
POWERS = tuple(RADIX ** i for i in range(4))
RHO = (3, 5, 3, 3)


def encode(weight):
    return sum(p * int(x) for p, x in zip(POWERS, weight))


def decode(number):
    weight = []
    for _ in range(4):
        number, coordinate = divmod(number + RADIX // 2, RADIX)
        weight.append(coordinate - RADIX // 2)
    assert number == 0
    return tuple(weight)


def dominant(number):
    shifted = [x + y for x, y in zip(decode(number), RHO)]
    length = 0
    while True:
        labels = [sum(a * x for a, x in zip(row, shifted)) for row in CARTAN]
        for i, label in enumerate(labels):
            if label < 0:
                shifted[i] -= label
                length += 1
                break
        else:
            if 0 in labels:
                return None, None
            return tuple(x-y for x,y in zip(shifted, RHO)), length


def sorted_insert(values, v, exterior=False):
    index = bisect_left(values, v)
    if exterior and index != len(values) and values[index] == v:
        return None, 0
    return values[:index] + (v,) + values[index:], index


class WeightQuotient:
    def __init__(self, bgg, j, k):
        self.factory = factory = ModuleFactory(bgg.LA)
        self.phi = {int(index): tuple(tuple(map(int, term)) for term in terms)
                    for index, terms in compute_phi(bgg).items()}
        u = factory.build_component('u', 'coad')
        g = factory.build_component('g')
        n = factory.build_component('n')
        self.actions = [
            {tuple(map(int,key)): tuple((int(k), int(a)) for k,a in value.items())
             for key,value in component.action.items()} for component in (u,g,n)
        ]
        weights = {int(index): encode(weight) for index, weight in factory.weight_dic.items()}
        self.parts = []
        for r in range(j + k // 2 + 1):
            if not 0 <= j-r <= len(n.basis):
                continue
            tensor = ((u, j+k//2-r, True), (u, r, False), (n, j-r, False))
            groups = []
            for component, degree, symmetric in tensor:
                chooser = combinations_with_replacement if symmetric else combinations
                indexed = defaultdict(list)
                for term in chooser(sorted(map(int, component.basis)), degree):
                    indexed[sum(weights[x] for x in term)].append(term)
                groups.append(indexed)
            self.parts.append(groups)
        self.character = Counter()
        for sym, hor, vert in self.parts:
            pair = Counter()
            for a, sym_terms in sym.items():
                for b, hor_terms in hor.items():
                    pair[a+b] += len(sym_terms)*len(hor_terms)
            for d, mult in pair.items():
                for c, vert_terms in vert.items():
                    self.character[d+c] += mult*len(vert_terms)
        self.basis = lru_cache(None)(self.basis)
        self.root_action = lru_cache(80000)(self.root_action)

    def basis(self, weight):
        terms = []
        for sym, hor, vert in self.parts:
            for a, sym_terms in sym.items():
                for b, hor_terms in hor.items():
                    for v in vert.get(weight-a-b, ()):
                        terms.extend((s,h,v) for s in sym_terms for h in hor_terms)
        assert len(terms) == self.character[weight]
        return terms, {term: index for index, term in enumerate(terms)}

    def root_action(self, generator, term):
        image = Counter()
        for segment, values in enumerate(term):
            for pos, value in enumerate(values):
                remaining = values[:pos] + values[pos+1:]
                for new, coeff in self.actions[segment].get((generator, value), ()):
                    if segment == 1 and new in self.phi:
                        # The relation inserts the Borel generator as the first
                        # horizontal factor, and its image as the first vertical.
                        horizontal_sign = (-1) ** (len(remaining)-pos)
                        for n, u, phi_coeff in self.phi[new]:
                            vertical, npos = sorted_insert(term[2], n, exterior=True)
                            if vertical is not None:
                                symmetric, _ = sorted_insert(term[0], u)
                                vertical_sign = (-1) ** (len(term[2])-npos)
                                image[symmetric, remaining, vertical] -= (
                                    coeff*phi_coeff*horizontal_sign*vertical_sign
                                )
                        continue
                    replacement, target_pos = sorted_insert(remaining, new, segment != 0)
                    if replacement is not None:
                        sign = (-1) ** (target_pos-pos) if segment != 0 else 1
                        image[term[:segment] + (replacement,) + term[segment+1:]] += coeff*sign
        return tuple((key, coefficient) for key, coefficient in image.items() if coefficient)

    def evaluate(self, operator, term):
        image = Counter()
        for sequence, scalar in operator:
            current = {term: scalar}
            for generator in sequence:
                nxt = Counter()
                for monomial, coeff in current.items():
                    for target, factor in self.root_action(generator, monomial):
                        nxt[target] += coeff*factor
                current = {key: value for key, value in nxt.items() if value}
                if not current:
                    break
            image.update(current)
        return image



class ExactMapSolver(BGGMapSolver):
    """Exact PBW division by leading terms, with zero remainder required."""

    def __init__(self, bgg, weight_set, highest):
        self.BGG = bgg
        self.action_dic = weight_set.dot_orbit(highest)
        self.max_len = bgg.max_word_length
        self.maps = bgg._maps.setdefault(highest, {})
        self._compute_initial_maps()
        self.exponents = lru_cache(None)(self.exponents)
        self.root_order = sorted(bgg.alpha_to_index, key=bgg.PBW._basis_key)
        self.root_pos = {root: i for i, root in enumerate(self.root_order)}

    def exponents(self, monomial):
        result = [0] * len(self.root_order)
        for root in monomial.to_word_list():
            result[self.root_pos[root]] += 1
        return tuple(result)

    def lead(self, polynomial):
        monomial, coefficient = max(
            polynomial.monomial_coefficients(copy=False).items(),
            key=lambda pair: (sum(self.exponents(pair[0])), self.exponents(pair[0])),
        )
        return self.exponents(monomial), coefficient

    def _solve_problem(self, problem):
        denominator = problem['known_LHS']
        powers, coefficient = self.lead(denominator)
        remainder = problem['RHS']
        solution = self.BGG.PBW.zero()
        while remainder:
            highest, scalar = self.lead(remainder)
            diff = tuple(a-b for a,b in zip(highest,powers))
            assert min(diff) >= 0, (problem['edge'], highest, powers)
            term = self.BGG.PBW.one()
            for root, power in zip(self.root_order,diff):
                if power:
                    term *= self.BGG.PBW_alg_gens[root] ** power
            term *= scalar/coefficient
            remainder -= (denominator*term if problem['side'] == 'left' else term*denominator)
            assert not remainder or self.lead(remainder)[0] != highest
            solution += term
        self.maps[problem['edge']] = solution

    def needed(self, degree, required):
        columns = (range(self.max_len, degree-1, -1) if degree > self.max_len/2
                   else range(degree+2))
        known = set(self.maps)
        plans = {}
        for c in columns:
            if required.issubset(known):
                break
            layer = {}
            for a,b,d,e,_ in self.BGG.cycles:
                edges = ((a,b),(b,d),(a,e),(e,d))
                missing = [i for i,edge in enumerate(edges) if edge not in known]
                if len(missing) != 1:
                    continue
                index = missing[0]
                edge = edges[index]
                if len(edge[-1]) != c:
                    continue
                cost = int(sum(self.action_dic[a]-self.action_dic[d]))
                if edge not in layer or cost < layer[edge][0]:
                    layer[edge] = (cost,index,edges)
            plans.update(layer)
            known.update(layer)
        assert required.issubset(known), required.difference(known)

        def evaluate(edge):
            if edge not in self.maps:
                _,index,edges = plans[edge]
                other = 2 if index < 2 else 0
                denominator = evaluate(edges[index ^ 1])
                rhs = evaluate(edges[other+1])*evaluate(edges[other])
                self._solve_problem({
                    'known_LHS':denominator, 'RHS':rhs, 'edge':edge,
                    'side':'left' if index % 2 == 0 else 'right',
                })
            return self.maps[edge]

        for edge in sorted(required):
            evaluate(edge)
        return self.maps


def reduced_rank(operator, prime=None):
    """Peel sparse pivots before Sage's rank computation."""
    entries = {key: (int(value) if prime is None else int(value)%prime)
               for key,value in operator.dict().items()
               if prime is None or int(value)%prime}
    rows = defaultdict(set)
    columns = defaultdict(set)
    for i,j in entries:
        rows[i].add(j)
        columns[j].add(i)
    pending = deque((0,key) for key, values in rows.items() if len(values) in (1,2))
    pending.extend((1,key) for key, values in columns.items() if len(values) in (1,2))
    rank = 0
    while pending:
        side,key = pending.popleft()
        active = (rows if side == 0 else columns).get(key)
        if active is None or len(active) not in (1,2):
            continue
        opposing = columns if side == 0 else rows
        def pivot(candidate):
            return (key,candidate) if side == 0 else (candidate,key)
        allowed = [index for index in active if prime is not None
                   or len(active) == 1 or len(opposing[index]) == 1
                   or abs(entries[pivot(index)]) == 1]
        if not allowed:
            continue
        partner = min(allowed,key=lambda index: (len(opposing[index]),index))
        i,j = pivot(partner)
        i_neighbors, j_neighbors = rows[i] - {j}, columns[j] - {i}
        if i_neighbors and j_neighbors:
            inverse = entries[i,j] if prime is None else pow(entries[i,j],-1,prime)
            for ii in j_neighbors:
                multiplier = entries[ii,j]*inverse
                for jj in i_neighbors:
                    old = entries.get((ii,jj),0)
                    value = old-multiplier*entries[i,jj]
                    if prime is not None:
                        value %= prime
                    if value:
                        entries[ii,jj] = value
                        if not old:
                            rows[ii].add(jj)
                            columns[jj].add(ii)
                    elif old:
                        del entries[ii,jj]
                        rows[ii].remove(jj)
                        columns[jj].remove(ii)
                        if len(columns[jj]) in (1,2):
                            pending.append((1,jj))
        for jj in rows.pop(i):
            columns[jj].remove(i)
            if len(columns[jj]) in (1,2):
                pending.append((1,jj))
            entries.pop((i,jj))
        for ii in columns.pop(j):
            rows[ii].remove(j)
            if len(rows[ii]) in (1,2):
                pending.append((0,ii))
            entries.pop((ii,j))
        rank += 1
    row_index = {i:k for k,i in enumerate(i for i, cols in rows.items() if cols)}
    col_index = {j:k for k,j in enumerate(j for j, rs in columns.items() if rs)}
    if entries:
        data = {(row_index[i],col_index[j]):value for (i,j),value in entries.items()}
        nr,nc = len(row_index),len(col_index)
        field = ZZ if prime is None else GF(prime)
        cutoff = 1500000 if prime is None else 32000000
        rank += int(matrix(field,nr,nc,data,sparse=nr*nc >= cutoff).rank())
    return rank


class BGGCalculation:
    def __init__(self):
        self.bgg = BGGComplex('D4')
        self.bgg.compute_signs()
        self.weights = WeightSet.from_bgg(self.bgg)

    def signed_edges(self, degree, dimensions):
        return [(s,t) for s,t in self.bgg.arrows if len(s) == degree
                and dimensions[s] and dimensions[t]]

    def differential(self, quotient, orbit, degree, edges, operators):
        source = {}
        target = {}
        sizes = []
        for offsets, step in ((source, degree), (target, degree+1)):
            total = 0
            for w in self.bgg.column[step]:
                offsets[w] = total
                total += quotient.character[orbit[w]]
            sizes.append(total)
        entries = {}
        for edge in edges:
            s,t = edge
            terms, _ = quotient.basis(orbit[s])
            _, lookup = quotient.basis(orbit[t])
            operator = operators[edge]
            for column, term in enumerate(terms, start=source[s]):
                for image, value in quotient.evaluate(operator, term).items():
                    if value:
                        entries[target[t] + lookup[image], column] = value
        return matrix(ZZ, sizes[1], sizes[0], entries, sparse=True)

    def component_differentials(self, q, highest, degree):
        orbit = {w: encode(weight) for w,weight in self.weights.get_vertex_weights(highest).items()}
        dimensions = {w: q.character[weight] for w,weight in orbit.items()}
        edges = {i: self.signed_edges(i, dimensions) for i in (degree-1, degree)}
        operators = {}
        if any(edges.values()):
            if degree == 0:
                for s,t in edges[0]:
                    assert s == '' and len(t) == 1
                    label = sum(x*y for x,y in zip(CARTAN[int(t)-1],highest))
                    root = -self.bgg.lattice.alpha()[int(t)]
                    generator = int(q.factory.root_to_index[root])
                    operators[s,t] = [((generator,)*(label+1), self.bgg.signs[s,t])]
            else:
                solver = ExactMapSolver(self.bgg, self.weights, highest)
                maps = solver.needed(degree, set(edges[degree-1] + edges[degree]))
                for s,t in edges[degree-1] + edges[degree]:
                    coefficients = maps[s,t].monomial_coefficients()
                    assert all(coefficient in ZZ for coefficient in coefficients.values()), (highest,s,t)
                    operators[s,t] = [
                        (tuple(int(q.factory.root_to_index[root])
                               for root in monomial.to_word_list()[::-1]), int(coeff)*self.bgg.signs[s,t])
                        for monomial,coeff in coefficients.items()
                    ]
        incoming, outgoing = (self.differential(q, orbit, i, edges[i], operators)
                              for i in (degree-1, degree))
        return orbit,incoming,outgoing

    def component(self, q, highest, degree, check, lower=None):
        _,incoming,outgoing = self.component_differentials(q,highest,degree)
        if check:
            assert (outgoing * incoming).is_zero(), (highest, degree)
        d = incoming.nrows()
        print('DIFFERENTIALS', highest, d, incoming.dimensions(), outgoing.dimensions(), flush=True)
        method = 'integer'
        if lower is not None:
            prime = 1000003
            modular_ranks = tuple(reduced_rank(operator, prime)
                                  for operator in (incoming,outgoing))
            if d - sum(modular_ranks) == lower:
                return lower, d, modular_ranks, f'modular equality at {prime}'
        ranks = reduced_rank(incoming), reduced_rank(outgoing)
        h = d-sum(ranks)
        assert h >= 0 and (lower is None or h >= lower)
        return h, d, ranks, method

    def cell(self, row, column, check=False, bounds=None, invariant=None, support_only=False, only_weight=None, without_invariants=False):
        i,j,k = row-column,row+column,-2*row
        q = WeightQuotient(self.bgg,j,k)
        candidates = set()
        for weight in q.character:
            highest,length = dominant(weight)
            if length == i:
                candidates.add(highest)
        print('SUPPORT', row, column, len(q.character), len(candidates), flush=True)
        if support_only:
            chains = []
            for highest in sorted(candidates):
                orbit = self.weights.get_vertex_weights(highest)
                dims = [sum(q.character[encode(orbit[w])] for w in self.bgg.column[degree])
                        for degree in (i-1,i,i+1)]
                chains.append((highest,dims))
            return {'type':'D4','r':row,'c':column,'chains':chains}
        if only_weight is not None:
            assert only_weight in candidates
            candidates = {only_weight}
        if without_invariants:
            candidates.discard((0,)*4)
        ranks = []
        constituents = []
        for highest in sorted(candidates,key=lambda mu: (not any(mu),mu)):
            if highest == (0,)*4 and invariant is not None:
                if invariant:
                    constituents.append((highest,invariant))
                ranks.append((highest,None,None,'saved exact invariant'))
                continue
            lower = None if bounds is None else bounds.get(highest, 0)
            mult,d,pair,method = self.component(q,highest,i,check,lower)
            ranks.append((highest,d,pair,method))
            print('WEIGHT', row, column, highest, d, pair, mult, method, flush=True)
            if mult:
                constituents.append((highest,mult))
        dimension = sum(int(self.weights.highest_weight_rep_dim(highest))*multiplicity
                        for highest,multiplicity in constituents)
        return {'type':'D4', 'r':row, 'c':column,
                'constituents':constituents, 'dimension':dimension,
                'ranks':ranks, 'without_invariants':without_invariants}



def known_bounds(repo, row, column):
    directory = repo / 'data/verification/d4-f4'
    records = json.loads((repo/'data/centers.json').read_text())['records']
    table = next(record['table'] for record in records if record['id'] == 'd4-principal')
    receipt = json.loads((directory/'bgg-cells.json').read_text())['D4']
    invariants = json.loads((directory/'bgg-invariants.json').read_text())['D4']
    zero = (0,)*4
    bound = {zero: table[row-column][0]}
    for b in range(1,column):
        a = row-column+b
        if table[a][b] is None:
            continue
        decomposition = next((cell['constituents'] for cell in receipt
                              if (cell['row'],cell['column']) == (a,b)), None)
        if decomposition is None:
            bound[zero] = max(bound[zero],table[a][b])
        else:
            for rep in decomposition:
                mu = tuple(rep['weight'])
                bound[mu] = max(bound.get(mu,0), rep['multiplicity'])
    for cell in invariants:
        if cell['row']-cell['column'] == row-column and cell['column'] <= column:
            bound[zero] = max(bound[zero],cell['multiplicity'])
    return bound


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--check', action='store_true')
    parser.add_argument('--bounds-only', action='store_true')
    parser.add_argument('--support-only', action='store_true')
    parser.add_argument('--without-invariants', action='store_true')
    parser.add_argument('--weight', type=lambda s: tuple(map(int,s.split(','))))
    parser.add_argument('--modular-bounds', type=Path)
    parser.add_argument('--reuse-invariants', type=Path)
    parser.add_argument('cells', nargs='+')
    args = parser.parse_args()
    calculation = BGGCalculation()
    if args.bounds_only and type(calculation).__name__ != 'QuotientCalculation':
        parser.error('--bounds-only requires d4_quotient_rank.py')
    calculation.bounds_only = args.bounds_only
    prior = {} if args.reuse_invariants is None else {
        (entry['row'],entry['column']): entry['multiplicity']
        for entry in json.loads(args.reuse_invariants.read_text())['D4']
    }
    for arg in args.cells:
        start = time.monotonic()
        row,column = map(int,arg.split(','))
        bounds = (None if args.modular_bounds is None
                  else known_bounds(args.modular_bounds,row,column))
        result = calculation.cell(row,column,check=args.check,bounds=bounds,invariant=prior.get((row,column)),support_only=args.support_only,only_weight=args.weight,without_invariants=args.without_invariants)
        if args.bounds_only:
            result['upper_bounds_only'] = True
        result['seconds'] = round(time.monotonic()-start,2)
        print(json.dumps(result),flush=True)


if __name__ == '__main__':
    main()
