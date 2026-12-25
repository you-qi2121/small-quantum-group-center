"""Extract cell-level G-module decompositions from the pinned atlas evidence."""
from collections import Counter
from functools import cache
import json
from pathlib import Path
import re

ROOT = Path(__file__).resolve().parents[1]
CATALOG = ROOT / 'data/centers.json'
RECEIPT = ROOT / 'data/verification/d4-f4/bgg-cells.json'
ROW = re.compile(r'\{\\scriptstyle i\+j=(\d+)\}&(.*?)\\\\')
TERM = re.compile(r'(?:\\mathbb\{C\}|L_\{(?P<weight>\d+(?:,\d+)*)\})(?:\^\{(?P<mult>\d+)\})?')
ROOT_TERM = re.compile(r'(?P<coeff>\d*)\\alpha_\{(?P<index>\d+)\}')


def weight_key(label, rank):
    if label == r'\mathbb{C}':
        return (0,) * rank
    assert label.startswith(r'L\left(') and label.endswith(r'\right)'), label
    weight = [0] * rank
    for term in label.removeprefix(r'L\left(').removesuffix(r'\right)').replace(' ', '').split('+'):
        match = ROOT_TERM.fullmatch(term)
        assert match, label
        index = int(match['index']) - 1
        assert 0 <= index < rank and weight[index] == 0, label
        weight[index] = int(match['coeff'] or 1)
    return tuple(weight)


def published_cells(record, rank, dimensions):
    source = (ROOT / record['table_file']).read_text(encoding='utf-8')
    representation_table, *_ = source.split(r'\hline')
    for line in representation_table.splitlines():
        row = ROW.search(line)
        if row is None:
            continue
        r, remainder = row.groups()
        assert int(r) % 2 == 0
        for c, formula in enumerate(remainder.split('&')):
            formula = ''.join(formula.split())
            if 'L_' not in formula:
                continue
            constituents = []
            position = 0
            for term in TERM.finditer(formula):
                assert position == term.start(), formula
                key = (tuple(map(int, term['weight'].split(',')))
                       if term['weight'] else (0,) * rank)
                constituents.append({
                    'weight': list(key),
                    'multiplicity': int(term['mult'] or 1),
                    'dimension': dimensions[key],
                })
                position = term.end()
            assert position == len(formula), formula
            yield {'row': int(r) // 2, 'column': c, 'constituents': constituents}


def rank_four_cells(lie_type, table, receipt):
    n = len(table) - 1
    for cell in receipt[lie_type]:
        constituents = cell['constituents']
        if any(any(rep['weight']) for rep in constituents):
            r, c = cell['row'], cell['column']
            for row, column in sorted({(r, c), (n - c, n - r)}):
                yield {'row': row, 'column': column, 'constituents': constituents}


@cache
def singular_annotations():
    from d4_singular import catalog, load
    return {r['id']: r.get('nontrivial_cells',[]) for r in catalog(load())}

def annotations(record, receipt):
    if record['g_action'] != 'Nontrivial':
        assert not any(rep['dimension'] > 1 for rep in record['representations'])
        return []
    rank = int(record['lie_type'][1:])
    modules = {weight_key(rep['highest_weight_latex'], rank): rep
               for rep in record['representations']}
    dimensions = {weight: rep['dimension'] for weight, rep in modules.items()}
    table = record['table']
    if record['id'] == 'b4-principal':
        evidence = json.loads((ROOT/'data/verification/b4/certified-computation.json').read_text(encoding='utf-8'))
        cells = rank_four_cells('B4',table,{'B4':evidence['exact_interior_cells']})
    elif record['id'] == 'c4-principal':
        evidence = json.loads((ROOT/'data/verification/c4/certified-computation.json').read_text(encoding='utf-8'))
        cells = (dict(row=x['row'], column=x['column'], constituents=x['constituents'])
                 for x in evidence['exact_interior_cells']
                 if any(any(t['weight']) for t in x['constituents']))
    elif record['lie_type']=='C3' and not record.get('table_file'):
        from c3_singular import record as c3_record, load
        j = ''.join(map(str,record['parabolic_subset']))
        cells = c3_record(j,load()[j])['nontrivial_cells']
    elif record['lie_type']=='D4' and record['block']=='Singular':
        cells = singular_annotations()[record['id']]
    elif record['lie_type'] in receipt:
        cells = rank_four_cells(record['lie_type'], table, receipt)
    else:
        cells = published_cells(record, rank, dimensions)
    cells = sorted(cells, key=lambda cell: (cell['row'], cell['column']))
    locations = set()
    totals = Counter()
    for cell in cells:
        r, c = cell['row'], cell['column']
        assert (r, c) not in locations, (record['id'], r, c)
        locations.add((r, c))
        constituents = cell['constituents']
        weights = set()
        for rep in constituents:
            key = tuple(rep['weight'])
            assert key not in weights and rep['multiplicity'] > 0, (record['id'], cell)
            assert dimensions[key] == rep['dimension'], (record['id'], cell)
            weights.add(key)
            if any(key):
                totals[key] += rep['multiplicity']
        assert any(any(key) for key in weights), (record['id'], cell)
        assert sum(x['dimension'] * x['multiplicity'] for x in constituents) == table[r][c], (
            record['id'], cell, table[r][c])
    assert totals == {weight: rep['multiplicity'] for weight, rep in modules.items() if any(weight)}, record['id']
    return cells


def main():
    data = json.loads(CATALOG.read_text(encoding='utf-8'))
    receipt = json.loads(RECEIPT.read_text(encoding='utf-8'))
    for record in data['records']:
        cells = annotations(record, receipt)
        if cells:
            record['nontrivial_cells'] = cells
        else:
            record.pop('nontrivial_cells', None)
    newline = '\r\n' if b'\r\n' in CATALOG.read_bytes() else '\n'
    CATALOG.write_text(json.dumps(data, indent=2) + '\n', encoding='utf-8', newline=newline)
    annotated = [r for r in data['records'] if r.get('nontrivial_cells')]
    print(f"Annotated {sum(len(r['nontrivial_cells']) for r in annotated)} cells in {len(annotated)} blocks.")


if __name__ == '__main__':
    main()
