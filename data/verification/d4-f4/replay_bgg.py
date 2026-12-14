"""Replay saved cells with the pinned, patched Hemelsoet–Voorhaar code in Sage."""
import json
from pathlib import Path

from bggcohomology.bggcomplex import BGGComplex
from bggcohomology.la_modules import BGGCohomology
from bggcohomology.quantum_center import Eijk_basis, Mjk
from direct_quotient import DirectQuotient
from d4_weight_bgg import BGGCalculation, known_bounds

RECEIPT = Path(__file__).with_name('bgg-cells.json')
INVARIANT_RECEIPT = RECEIPT.with_name('bgg-invariants.json')


def compute_cell(bgg, row, column, *, invariants_only=False, relations_only=False):
    i, j, k = row - column, row + column, -2 * row
    module = Mjk(bgg, j, k)
    direct = not relations_only and (column >= 2 or (bgg.root_system == 'F4' and row >= 5))
    quotient = DirectQuotient(bgg, module) if direct else Eijk_basis(
        bgg, j, k, target_module=module
    )
    cohomology = BGGCohomology(bgg, module, coker=quotient)
    has_basis = quotient.has_basis if direct else lambda mu: bool(quotient.basis_indices[mu])
    cohomology.regular_weights = [entry for entry in cohomology.regular_weights
                                  if has_basis(entry[0])]
    weight = (0,) * bgg.rank if invariants_only else None
    try:
        result = cohomology.cohomology(i, mu=weight)
    finally:
        if direct:
            quotient.__getitem__.cache_clear()
            quotient.has_basis.cache_clear()
    return {
        'row': row,
        'column': column,
        'dimension': int(cohomology.betti_number(result)),
        'constituents': [
            {'weight': list(map(int, weight)),
             'multiplicity': int(multiplicity),
             'dimension': int(cohomology.weight_set.highest_weight_rep_dim(weight))}
            for weight, multiplicity in result
        ],
    }


def main():
    receipt = json.loads(RECEIPT.read_text(encoding='utf-8'))
    invariants = json.loads(INVARIANT_RECEIPT.read_text(encoding='utf-8'))
    for lie_type, cells in receipt.items():
        bgg = BGGComplex(lie_type)
        weight_calculation = None
        for cell in cells:
            if 'weight_space_trace' in cell:
                assert lie_type == 'D4'
                weight_calculation = weight_calculation or BGGCalculation()
                row,column = cell['row'],cell['column']
                invariant = next((c['multiplicity'] for c in invariants['D4']
                                  if (c['row'],c['column']) == (row,column)), None)
                bounds = known_bounds(RECEIPT.parents[3],row,column)
                result = weight_calculation.cell(row,column,bounds=bounds,invariant=invariant)
                actual = {
                    'row': row, 'column': column, 'dimension': result['dimension'],
                    'constituents': [
                        {'weight': list(weight), 'multiplicity': multiplicity,
                         'dimension': int(weight_calculation.weights.highest_weight_rep_dim(weight))}
                        for weight,multiplicity in sorted(result['constituents'])
                    ],
                }
                expected = {key:value for key,value in cell.items() if key != 'weight_space_trace'}
                assert actual == expected, (lie_type, actual, expected)
                print(f"{lie_type} {row},{column}: {actual['dimension']}", flush=True)
                continue
            actual = compute_cell(bgg, cell['row'], cell['column'])
            assert actual == cell, (lie_type, actual, cell)
            if lie_type == 'D4' and cell['column'] == 2 and cell['row'] in (9, 10):
                assert compute_cell(bgg, cell['row'], 2, relations_only=True) == actual
            print(f"{lie_type} {cell['row']},{cell['column']}: {cell['dimension']}", flush=True)
        for cell in invariants.get(lie_type, []):
            actual = compute_cell(bgg, cell['row'], cell['column'], invariants_only=True)
            assert actual['dimension'] == cell['multiplicity'], (lie_type, actual, cell)
            print(f"{lie_type} {cell['row']},{cell['column']} invariants: {cell['multiplicity']}", flush=True)


if __name__ == '__main__':
    main()
