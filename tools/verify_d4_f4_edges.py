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
    verify_d4_adjoint(bgg["D4"])
    for lie_type, data in result.items():
        table, _ = catalog_data(lie_type, data, bgg[lie_type])
        known = [value for row in table for value in row if value is not None]
        print(f"{lie_type}: {len(known)}/{data['total_cells']} exact cells, "
              f"subtotal {sum(known)}, "
              f"invariant lower bound {data['affine_springer_invariant_lower_bound']}")


if __name__ == '__main__':
    main()
