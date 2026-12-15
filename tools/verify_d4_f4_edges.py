"""Recompute the D4/F4 Hodge edges and principal-block lower bounds."""
from collections import Counter, deque
from fractions import Fraction
from functools import cache
from itertools import combinations, combinations_with_replacement, product
from math import prod
import json
from pathlib import Path
import re
import sys

ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / 'data/upstream/D4-s0-[].tex'
RECEIPT = ROOT / 'data/verification/d4-f4/edges.json'
BGG_RECEIPT = RECEIPT.with_name('bgg-cells.json')
# Entries A[i][j] are <alpha_j, alpha_i^vee>.
CARTAN = {
    'D4': ((2, -1, 0, 0), (-1, 2, -1, -1), (0, -1, 2, 0), (0, -1, 0, 2)),
    'F4': ((2, -1, 0, 0), (-1, 2, -1, 0), (0, -2, 2, -1), (0, 0, -1, 2)),
}
EXPONENTS = {'D4': (1, 3, 3, 5), 'F4': (1, 5, 7, 11)}


def weyl_lengths(cartan):
    # A Weyl element is represented by its images of the simple roots.
    identity = tuple(tuple(int(i == j) for i in range(4)) for j in range(4))
    lengths = {identity: 0}
    pending = deque([identity])
    while pending:
        element = pending.popleft()
        for i in range(4):
            reflected = tuple(
                tuple(column[k] - cartan[i][j] * element[i][k] for k in range(4))
                for j, column in enumerate(element)
            )
            if reflected not in lengths:
                lengths[reflected] = lengths[element] + 1
                pending.append(reflected)
    return lengths


def length_distribution(cartan):
    counts = Counter(weyl_lengths(cartan).values())
    return [counts[i] for i in range(max(counts) + 1)]


def imported_d4():
    rows = re.findall(r'\{\\scriptstyle i\+j=\d+\}&(.+?)\\\\', SOURCE.read_text())
    numeric_rows = rows[len(rows) // 2:]
    assert len(numeric_rows) == 13
    table = []
    for r, row in enumerate(numeric_rows):
        cells = [int(value) for value in row.split('&') if value.strip()]
        assert len(cells) == r + 1
        table.append([value if value >= 0 else None for value in cells])
    assert sum(value for row in table for value in row if value is not None) == 644
    return table


def compute(lie_type):
    counts = length_distribution(CARTAN[lie_type])
    exponents = EXPONENTS[lie_type]
    factors = Counter(map(sum, product(*(range(1 + e) for e in exponents))))
    assert counts == [factors[i] for i in range(1 + sum(exponents))]
    assert counts == counts[::-1]
    n = len(counts) - 1
    table = imported_d4() if lie_type == 'D4' else [[None] * (r + 1) for r in range(n + 1)]
    edges = {}
    for i, value in enumerate(counts):
        edges[i, 0] = value
        edges[n, n - i] = value
    for (row, column), value in edges.items():
        assert table[row][column] in (None, value)
        table[row][column] = value

    # Each row of the fixed-i chain is bounded below by the largest known
    # dimension at least as far from its Lefschetz midpoint.
    # All known constituents used here are trivial G-modules.
    lefschetz_bound = 0
    for i in range(n + 1):
        chain = [table[r][r - i] for r in range(i, n + 1)]
        lower = 0
        for k in range((len(chain) + 1) // 2):
            opposite = len(chain) - 1 - k
            if chain[k] is not None and chain[opposite] is not None:
                assert chain[k] == chain[opposite]
            known = chain[k] if chain[k] is not None else chain[opposite]
            if known is not None:
                assert known >= lower
                lower = known
            lefschetz_bound += lower * (1 if k == opposite else 2)

    known = [value for row in table for value in row if value is not None]
    h = max(exponents) + 1
    return {
        'coxeter_number': h,
        'positive_roots': n,
        'weyl_group_order': sum(counts),
        'weyl_exponents': list(exponents),
        'length_distribution': counts,
        'exact_edge_cells': len(edges),
        'known_cells': len(known),
        'total_cells': (n + 1) * (n + 2) // 2,
        'known_dimension_subtotal': sum(known),
        'lefschetz_invariant_lower_bound': lefschetz_bound,
        'affine_springer_invariant_lower_bound': (h + 1) ** len(exponents),
        'table': table,
    }


@cache
def positive_coroots(lie_type):
    cartan = CARTAN[lie_type]
    simple = [tuple(int(i == j) for i in range(4)) for j in range(4)]
    roots = set(simple)
    pending = deque(simple)
    while pending:
        root = pending.popleft()
        for i in range(4):
            pairing = sum(cartan[j][i] * root[j] for j in range(4))
            reflected = tuple(root[j] - pairing * int(i == j) for j in range(4))
            if reflected not in roots:
                roots.add(reflected)
                pending.append(reflected)
    return tuple(root for root in roots if min(root) >= 0)


@cache
def representation_dimension(lie_type, weight):
    labels = tuple(sum(a * b for a, b in zip(row, weight)) for row in CARTAN[lie_type])
    assert min(labels) >= 0, (lie_type, weight)
    roots = positive_coroots(lie_type)
    dim = prod(Fraction(sum((label + 1) * c for label, c in zip(labels, root)), sum(root))
               for root in roots)
    assert dim.denominator == 1
    return dim.numerator



def d4_adjoint_chain_dimensions(i, j, excess):
    # For D4 the positive coroot coordinates also give the positive roots.
    roots = positive_coroots('D4')
    negatives = tuple(tuple(-c for c in root) for root in roots)
    rho = tuple(sum(root[a] for root in roots) // 2 for a in range(4))
    adjoint = (1, 2, 1, 1)
    shifted = tuple(a + b for a, b in zip(rho, adjoint))

    def weight_sum(monomial):
        return tuple(sum(root[a] for root in monomial) for a in range(4))

    weights = Counter()
    for r in range(excess + 1):
        symmetric = map(weight_sum, combinations_with_replacement(roots, excess - r))
        horizontal = map(weight_sum, combinations(roots, r))
        vertical = map(weight_sum, combinations(negatives, j - r))
        for factors in product(symmetric, horizontal, vertical):
            weights[weight_sum(factors)] += 1
    result = dict.fromkeys((i - 1, i, i + 1), 0)
    for element, length in weyl_lengths(CARTAN['D4']).items():
        if length in result:
            weight = tuple(
                sum(element[b][a] * shifted[b] for b in range(4)) - rho[a]
                for a in range(4)
            )
            result[length] += weights[weight]
    return tuple(result.values())


def verify_d4_adjoint(bgg_cells):
    assert d4_adjoint_chain_dimensions(i=8, j=12, excess=2) == (0, 4, 0)
    assert d4_adjoint_chain_dimensions(i=7, j=11, excess=2) == (0, 12, 10)
    center = next(cell for cell in bgg_cells if (cell['row'], cell['column']) == (10, 2))
    assert any(rep == {'weight': [1, 2, 1, 1], 'multiplicity': 4, 'dimension': 28}
               for rep in center['constituents'])


def d4_weight_character(row, column):
    roots = positive_coroots('D4')
    radix = (1, 128, 128**2, 128**3)
    positive = tuple(sum(a*b for a,b in zip(root,radix)) for root in roots)
    negative = tuple(-value for value in positive)
    character = Counter()
    j = row+column
    for r in range(column+1):
        symmetric = Counter(map(sum, combinations_with_replacement(positive,column-r)))
        horizontal = Counter(map(sum, combinations(positive,r)))
        vertical = Counter(map(sum, combinations(negative,j-r)))
        pair = Counter()
        for a, da in symmetric.items():
            for b, db in horizontal.items():
                pair[a+b] += da*db
        for a, da in pair.items():
            for b, db in vertical.items():
                character[a+b] += da*db
    return character


def d4_receipt_chains(row, column, *, from_degree_zero=False):
    character = d4_weight_character(row,column)
    cartan = CARTAN['D4']
    rho = (3,5,3,3)
    i = row-column
    candidates = set()
    for number in character:
        coords = []
        for shift in rho:
            number, residue = divmod(number+64,128)
            coords.append(residue-64+shift)
        assert number == 0
        length = 0
        while True:
            labels = [sum(a*b for a,b in zip(r,coords)) for r in cartan]
            negative = next((k for k,label in enumerate(labels) if label<0),None)
            if negative is None:
                if length == i and all(labels):
                    candidates.add(tuple(a-b for a,b in zip(coords,rho)))
                break
            coords[negative] -= labels[negative]
            length += 1
    lengths = weyl_lengths(cartan)
    result = {}
    for weight in candidates:
        shifted = [a+b for a,b in zip(weight,rho)]
        start = 0 if from_degree_zero else i-1
        counts = [0]*(i+2-start)
        for element,length in lengths.items():
            if start <= length <= i+1:
                root = [sum(element[b][a]*shifted[b] for b in range(4))-rho[a] for a in range(4)]
                number = sum(root[a]*128**a for a in range(4))
                counts[length-start] += character[number]
        result[weight] = counts
    return result


def verify_triality(weight, item, observed, chains):
    source = tuple(item['source_weight'])
    assert source != weight and chains[source] == chains[weight]
    assert source[1] == weight[1]
    assert sorted(source[i] for i in (0,2,3)) == sorted(weight[i] for i in (0,2,3))
    original = observed[source]
    assert original['method'] == 'modular equality at 1000003'
    assert item['ranks'] == original['ranks']
    assert item['chain_dimension'] == original['chain_dimension']
    assert sum(item['ranks']) == item['chain_dimension']


def verify_d4_sector_ranks(sectors, dimensions, incoming, outgoing):
    assert {entry['sector']:entry['mult'] for entry in sectors} == {
        'standard':2,'trivial':1,'sign':1,
    } and len(sectors) == 3
    assert list(dimensions) == [
        sum(entry['mult']*entry['chains'][j] for entry in sectors) for j in range(3)
    ]
    for sector in sectors:
        previous,middle,following = sector['chains']
        rank_in,rank_out = sector['incoming_mod'],sector['outgoing_mod']
        assert 0 <= rank_in <= min(previous,middle)
        assert 0 <= rank_out <= min(middle-rank_in,following)
    assert sum(entry['mult']*entry['incoming_mod'] for entry in sectors) <= incoming
    assert sum(entry['mult']*entry['outgoing_mod'] for entry in sectors) == outgoing


def verify_d4_weight_traces(bgg_cells, invariants, table):
    invariant_by_cell = {(item['row'],item['column']): item['multiplicity']
                         for item in invariants}
    decompositions = {(item['row'],item['column']): {
        tuple(rep['weight']): rep['multiplicity'] for rep in item['constituents']
    } for item in bgg_cells}
    zero = (0,)*4
    global_equality = False
    for cell in bgg_cells:
        trace = cell.get('weight_space_trace')
        if trace is None:
            continue
        row,column = cell['row'],cell['column']
        chains = d4_receipt_chains(row,column)
        observed = {tuple(entry['weight']): entry for entry in trace}
        assert chains.keys() == observed.keys() and len(trace) == len(observed)
        unknown = decompositions[row,column].keys() - observed.keys()
        assert not unknown, unknown
        for weight, (previous, middle, following) in chains.items():
            item = observed[weight]
            mult = decompositions[row,column].get(weight,0)
            if item['method'] == 'saved exact invariant':
                assert weight == zero and mult == invariant_by_cell[row,column]
                assert item['chain_dimension'] is item['ranks'] is None
                continue
            assert item['chain_dimension'] == middle
            incoming,outgoing = item['ranks']
            assert 0 <= incoming <= min(middle,previous)
            assert 0 <= outgoing <= min(middle,following)
            assert middle-incoming-outgoing == mult
            if item['method'] == 'D4 triality':
                verify_triality(weight,item,observed,chains)
                continue
            if item['method'] == 'integer':
                continue
            assert item['method'] in ('modular equality at 1000003','modular equality at 127',
                                      'affine Springer equality at 1000003','affine Springer equality at 127')
            if 'triality_sectors' in item:
                verify_d4_sector_ranks(item['triality_sectors'],(previous,middle,following),incoming,outgoing)
            if item['method'] != 'modular equality at 1000003':
                dimensions = d4_receipt_chains(row,column,from_degree_zero=True)[weight]
                exact = 0
                for degree_dimension in dimensions[:-2]:
                    exact = degree_dimension-exact
                    assert exact >= 0
                assert incoming == exact
            if item['method'].startswith('affine Springer equality'):
                assert weight == zero
                global_equality = True
                continue
            lower = 0
            i = row-column
            for c in range(column):
                if (i+c,c) in decompositions:
                    lower = max(lower,decompositions[i+c,c].get(weight,0))
                elif weight == zero and table[i+c][c] is not None:
                    lower = max(lower,table[i+c][c])
            if weight == zero:
                lower = max([lower]+[v for (a,b),v in invariant_by_cell.items()
                                     if a-b == i and b <= column])
            assert lower == mult, (row,column,weight,lower,mult)
    if global_equality:
        edges = compute('D4')
        reconstructed, reps = catalog_data('D4',edges,bgg_cells)
        assert reconstructed == table
        assert all(v is not None for row in table for v in row)
        assert sum(rep['multiplicity'] for rep in reps if rep['dimension']==1) == (
            edges['affine_springer_invariant_lower_bound'])



def verify_d4_nontrivial_vanishing(table):
    proofs = json.loads(BGG_RECEIPT.with_name('d4-nontrivial-vanishing.json')
                        .read_text(encoding='utf-8'))
    seen = set()
    for proof in proofs:
        row,column = proof['row'],proof['column']
        assert 0 < column <= row and row+column <= 12 and table[row][column] is None
        assert (row,column) not in seen
        seen.add((row,column))
        chains = {weight:dims for weight,dims in d4_receipt_chains(row,column).items()
                  if any(weight)}
        trace = proof['nontrivial_weight_trace']
        observed = {tuple(entry['weight']):entry for entry in trace}
        assert len(trace) == len(observed) and observed.keys() == chains.keys()
        for weight,(previous,middle,following) in chains.items():
            item = observed[weight]
            assert item['chain_dimension'] == middle
            incoming,outgoing = item['ranks']
            assert 0 <= incoming <= min(previous,middle)
            assert 0 <= outgoing <= min(middle,following)
            assert incoming+outgoing == middle
            if item['method'] == 'D4 triality':
                verify_triality(weight,item,observed,chains)
            else:
                assert item['method'] in ('integer','modular equality at 1000003')


def d4_incoming_rank_profile(table):
    """Incoming ranks from exactness in the negative Hochschild degrees."""
    records = []
    for row, columns in enumerate(table):
        for column, value in enumerate(columns):
            if value is not None or row+column>12:
                continue
            i = row-column
            chains = []
            for weight,dimensions in sorted(d4_receipt_chains(row,column,from_degree_zero=True).items()):
                rank = 0
                for dimension in dimensions[:i]:
                    rank = dimension-rank
                    assert rank >= 0
                assert rank <= dimensions[i]
                chains.append({'weight':list(weight),'chain_dimensions':dimensions,'incoming_rank':rank})
            records.append({'row':row,'column':column,'chains':chains})
    return records


def verify_d4_incoming_rank_profile(table):
    receipt = BGG_RECEIPT.with_name('d4-incoming-ranks.json')
    assert json.loads(receipt.read_text(encoding='utf-8')) == d4_incoming_rank_profile(table)


def verify_d4_invariant_bounds(table, bgg_cells):
    path = BGG_RECEIPT.with_name('d4-invariant-bounds.json')
    exact = {(cell['row'],cell['column']):sum(rep['multiplicity']
                    for rep in cell['constituents'] if not any(rep['weight']))
             for cell in bgg_cells}
    seen = set()
    for entry in json.loads(path.read_text(encoding='utf-8')):
        row,column = entry['row'],entry['column']
        assert (row,column) not in seen and table[row][column] is None
        seen.add((row,column))
        dimensions = d4_receipt_chains(row,column,from_degree_zero=True)[(0,)*4]
        assert dimensions == entry['chain_dimensions']
        incoming = 0
        for term in dimensions[:-2]:
            incoming = term-incoming
        assert incoming == entry['incoming_rank']
        assert entry['prime'] in (127,1000003)
        outgoing = entry['outgoing_rank_mod_prime']
        if 'triality_sectors' in entry:
            verify_d4_sector_ranks(entry['triality_sectors'],dimensions[-3:],incoming,outgoing)
        assert 0 <= outgoing <= min(dimensions[-2]-incoming,dimensions[-1])
        assert entry['upper'] == dimensions[-2]-incoming-outgoing
        i = row-column
        lower = max(exact.get((i+c,c),table[i+c][c]) or 0 for c in range(column))
        assert entry['lower'] == lower <= entry['upper']


@cache
def f4_weight_data():
    cartan = CARTAN['F4']
    lengths = weyl_lengths(cartan)
    roots = sorted({root for element in lengths for root in element if min(root) >= 0})
    assert len(roots) == 24
    rho = tuple(sum(root[i] for root in roots) // 2 for i in range(4))
    assert tuple(sum(a*b for a,b in zip(row,rho)) for row in cartan) == (1,)*4
    return roots, rho, lengths


@cache
def f4_exterior_characters():
    roots, _, _ = f4_weight_data()
    characters = [Counter({0: 1})] + [Counter() for _ in roots]
    for used, root in enumerate(roots, start=1):
        shift = sum(a*256**i for i,a in enumerate(root))
        for d in range(used, 0, -1):
            characters[d].update({weight+shift: count for weight,count in characters[d-1].items()})
    return characters


@cache
def f4_horizontal_character(column, h):
    roots, _, _ = f4_weight_data()
    encoded = [sum(a*256**i for i,a in enumerate(root)) for root in roots]
    symmetric = Counter(map(sum, combinations_with_replacement(encoded,column-h)))
    horizontal = f4_exterior_characters()[h]
    factors = Counter()
    for a, da in symmetric.items():
        for b, db in horizontal.items():
            factors[a+b] += da*db
    return factors


def f4_chain_dimensions(row, column, weight):
    _, rho, lengths = f4_weight_data()
    shifted = tuple(a+b for a,b in zip(weight,rho))
    exterior = f4_exterior_characters()
    i, j = row-column, row+column
    factors = [(f4_horizontal_character(column, h), exterior[j-h])
               for h in range(column+1)]
    dimensions = [0]*(i+2)
    for element,degree in lengths.items():
        if degree > i+1:
            continue
        coordinates = [sum(element[b][a]*shifted[b] for b in range(4))-rho[a]
                       for a in range(4)]
        number = sum(a*256**u for u,a in enumerate(coordinates))
        for horizontal, vertical in factors:
            if len(horizontal) <= len(vertical):
                dimensions[degree] += sum(count * vertical[shift-number]
                                          for shift, count in horizontal.items())
            else:
                dimensions[degree] += sum(count * horizontal[shift+number]
                                          for shift, count in vertical.items())
    return dimensions


def f4_candidates(row, column):
    _, rho, _ = f4_weight_data()
    cartan = CARTAN['F4']
    exterior = f4_exterior_characters()
    support = {a-b for h in range(column+1) for a in f4_horizontal_character(column,h)
               for b in exterior[row+column-h]}
    candidates = set()
    for number in support:
        shifted = []
        for shift in rho:
            number, digit = divmod(number+128,256)
            shifted.append(digit-128+shift)
        assert number == 0
        length = 0
        while True:
            labels = [sum(a*b for a,b in zip(line,shifted)) for line in cartan]
            negative = next((i for i,label in enumerate(labels) if label<0),None)
            if negative is None:
                if length == row-column and all(labels):
                    candidates.add(tuple(a-b for a,b in zip(shifted,rho)))
                break
            shifted[negative] -= labels[negative]
            length += 1
    return candidates


def verify_f4_weight_ranks(cells):
    saved = json.loads(BGG_RECEIPT.with_name('f4-weight-ranks.json').read_text(encoding='utf-8'))
    computed = {
        (cell['row'], cell['column']): {
            tuple(rep['weight']): rep['multiplicity'] for rep in cell['constituents']
        }
        for cell in cells
    }
    checked = set()
    lower = {}
    upper = {}
    for record in saved:
        row,column = record['row'],record['column']
        assert 0 < column <= row and row+column <= 24
        weights = {}
        for item in record['weights']:
            weight = tuple(item['weight'])
            assert (row,column,weight) not in checked
            checked.add((row,column,weight))
            dimensions = f4_chain_dimensions(row,column,weight)
            assert dimensions == item['chain_dimensions']
            incoming = 0
            for term in dimensions[:-2]:
                incoming = term-incoming
                assert incoming >= 0
            assert incoming == item['incoming_rank'] <= dimensions[-2]
            middle, following = dimensions[-2:]
            outgoing = item.get('outgoing_rank')
            if outgoing is None:
                assert item['lower'] == max(0,middle-incoming-following)
            else:
                assert 0 <= outgoing <= min(middle-incoming,following)
                assert item['lower'] == item['upper'] == middle-incoming-outgoing
                modular_methods = ('surjective modulo 127', 'surjective modulo 1000003',
                                   'submatrix ranks modulo 1000003')
                assert item['method'] in ('integer', 'chain dimensions', *modular_methods)
                if item['method'] in modular_methods:
                    assert outgoing == min(middle-incoming,following)
                if item['method'] == 'submatrix ranks modulo 1000003':
                    rows, columns, intersection = item['submatrix_ranks']
                    assert 0 <= intersection <= min(rows, columns)
                    assert rows + columns - intersection == outgoing
                if item['method'] == 'chain dimensions':
                    assert min(middle-incoming,following) == 0
                weights[weight] = item['upper']
                upper[row, column, weight] = item['upper']
            if any(weight):
                # Along a fixed-i Lefschetz chain, injection gives the same
                # lower bound as far as the middle, and reflection gives the rest.
                for r in range(row,24-column+1):
                    key = (r,r-row+column,weight)
                    lower[key] = max(lower.get(key,0),item['lower'])
        if record['complete']:
            assert weights.keys() == f4_candidates(row,column)
            assert {weight:value for weight,value in weights.items() if value} == computed[row,column]
    for (row, column, weight), bound in lower.items():
        key = row, column, weight
        if key in upper:
            assert bound <= upper[key], (key, bound, upper[key])
        if (row, column) in computed:
            exact = computed[row, column].get(weight, 0)
            assert bound <= exact, (key, bound, exact)
    return sum(value*representation_dimension('F4',weight)
               for (_,_,weight),value in lower.items())


def catalog_data(lie_type, edges, bgg_cells):
    table = [row.copy() for row in edges['table']]
    n = edges['positive_roots']
    assert len(positive_coroots(lie_type)) == n
    zero = (0,) * 4
    seen = set()
    multiplicities = Counter({zero: edges['known_dimension_subtotal']})
    for cell in bgg_cells:
        row, column = cell['row'], cell['column']
        value = cell['dimension']
        assert 0 < column <= row and row + column <= n and value >= 0
        assert (row, column) not in seen
        seen.add((row, column))
        constituents = {tuple(rep['weight']): rep['multiplicity'] for rep in cell['constituents']}
        assert len(constituents) == len(cell['constituents'])
        for rep in cell['constituents']:
            assert rep['multiplicity'] > 0
            assert rep['dimension'] == representation_dimension(lie_type, tuple(rep['weight']))
        assert sum(rep['multiplicity'] * rep['dimension'] for rep in cell['constituents']) == value
        for a, b in {(row, column), (n - column, n - row)}:
            if table[a][b] is None:
                multiplicities.update(constituents)
                table[a][b] = value
            else:
                assert table[a][b] == value
                assert not (constituents.keys() - {zero})

    representations = []
    for weight, multiplicity in sorted(multiplicities.items()):
        if weight == zero:
            label = r'\mathbb{C}'
        else:
            summands = [f"{c if c != 1 else ''}\\alpha_{{{i}}}"
                        for i, c in enumerate(weight, start=1) if c]
            label = r'L\left(' + '+'.join(summands) + r'\right)'
        representations.append({
            'highest_weight_latex': label,
            'multiplicity': multiplicity,
            'dimension': representation_dimension(lie_type, weight),
        })
    assert sum(rep['multiplicity'] * rep['dimension'] for rep in representations) == sum(
        value for row in table for value in row if value is not None
    )
    return table, representations


def main():
    result = {lie_type: compute(lie_type) for lie_type in CARTAN}
    if sys.argv[1:] == ['--write']:
        RECEIPT.write_text(json.dumps(result, indent=2) + '\n', encoding='utf-8')
    else:
        assert not sys.argv[1:], 'Usage: python tools/verify_d4_f4_edges.py [--write]'
        assert json.loads(RECEIPT.read_text(encoding='utf-8')) == result
    bgg = json.loads(BGG_RECEIPT.read_text(encoding='utf-8'))
    assert bgg.keys() == result.keys()
    verify_d4_adjoint(bgg['D4'])
    invariants = json.loads(BGG_RECEIPT.with_name('bgg-invariants.json').read_text(encoding='utf-8'))
    table, _ = catalog_data('D4', result['D4'], bgg['D4'])
    verify_d4_weight_traces(bgg['D4'], invariants['D4'], table)
    verify_d4_nontrivial_vanishing(table)
    verify_d4_incoming_rank_profile(table)
    verify_d4_invariant_bounds(table,bgg['D4'])
    for lie_type, data in result.items():
        table, _ = catalog_data(lie_type, data, bgg[lie_type])
        known = [value for row in table for value in row if value is not None]
        print(f"{lie_type}: {len(known)}/{data['total_cells']} exact cells, "
              f"subtotal {sum(known)}, "
              f"invariant lower bound {data['affine_springer_invariant_lower_bound']}")


if __name__ == '__main__':
    main()
