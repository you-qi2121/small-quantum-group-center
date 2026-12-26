"""Replay the C4 principal-block differentials in integral monomial bases."""
from pathlib import Path
import json
import sys
import c4_coefficients as b
import c4_filtered
from b4_filtered import compile_action
from rank_four_bgg import resolution

DATA = Path(__file__).resolve().parents[1] / 'data/verification/c4/differential-ranks.json'
MODULE = b.module()
ENGINE = resolution(b, MODULE, b.reflect, compile_action=compile_action)


MIDPOINTS = [(10, 6), (9, 6), (9, 7), (8, 7)]
POSITIONS = ([(r, c) for c in (1, 2, 3) for r in range(c, b.N-c+1)]
             + [(11, 4), (12, 4)] + [(r, 4) for r in range(4, 11)]
             + [(10, 5), (11, 5)] + MIDPOINTS)
ADJOINT = (2, 2, 2, 1)
V308 = (2, 4, 4, 2)
V315 = (2, 3, 4, 2)
# The two distinct 594-dimensional modules and Sym^4 of the defining module.
SIGN_EXCLUSIONS = {(2, 4, 6, 4), (3, 4, 4, 2), (4, 4, 4, 2)}


def coverage(row, column):
    if (row, column) in MIDPOINTS:
        return 'sign' if row-column == 1 else 'midpoint'
    if (column == 4 and row <= 10) or (row, column) == (10, 5):
        return 'residual'
    if column >= 4 or (column == 3 and 5 <= row <= 10):
        return 'nontrivial'
    return 'full'


def selected(weight, scope):
    if scope == 'full':
        return True
    if scope in ('midpoint', 'sign'):
        if tuple(weight) in (V308, V315) or (scope == 'sign' and tuple(weight) in SIGN_EXCLUSIONS):
            return False
        scope = 'residual'
    if scope == 'residual':
        return tuple(weight) not in (b.ZERO, b.LITTLE, b.FOURTH, ADJOINT)
    assert scope == 'nontrivial'
    return any(weight)


def certify(row, column, weight, ch):
    if (row, column) in MIDPOINTS:
        import c4_sparse
        return c4_sparse.certify(ENGINE, MODULE, row, column, weight, ch)
    # The larger weight complexes are reduced using the A3 Levi of Sp8.
    filtered = ((weight == b.ZERO and column == 2 and 4 <= row <= 10) or
                (weight == b.ZERO and column == 3 and row <= 12) or
                (column == 3 and row <= 9) or column >= 4)
    if filtered:
        nested = weight == b.ZERO and column == 3 and row in (3, 4)
        return c4_filtered.certify(ENGINE, MODULE, row, column, weight, ch, nested=nested)
    return ENGINE.certify(row, column, weight, ch)


def cell(row, column):
    ch = b.character(row, column)
    scope = coverage(row, column)
    weights = {b.dominant(x)[0] for x in ch if b.dominant(x)[1] == row-column}
    entries = [certify(row, column, w, ch) for w in sorted(weights) if selected(w, scope)]
    for entry in entries:
        del entry["matrix_sha256"]  # Compare the two ranks independently of monomial order.
    print('C4', row, column, scope, [(r['dimension'], r['multiplicity']) for r in entries], flush=True)
    return dict(row=row, column=column, scope=scope, weights=entries)


def load():
    return json.loads(DATA.read_text(encoding='utf-8'))


def check(saved):
    assert cell(saved['row'], saved['column']) == saved, (saved['row'], saved['column'])


def verify(saved):
    import os
    b.verify_relations()
    assert [(d['row'], d['column']) for d in saved] == POSITIONS
    if os.environ.get('GITHUB_ACTIONS') == 'true' and sys.platform == 'linux':
        from concurrent.futures import ProcessPoolExecutor
        # Start the complexes with the largest middle terms first.
        jobs = sorted(saved, key=lambda d: -sum(w['chain_dimensions'][1] for w in d['weights']))
        with ProcessPoolExecutor(max_workers=3) as pool:
            list(pool.map(check, jobs))
    else:
        for saved_cell in saved:
            check(saved_cell)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run with assertions enabled.')
    saved = load()
    if len(sys.argv) == 3:
        row, column = map(int, sys.argv[1:])
        entry, = [e for e in saved if (e['row'], e['column']) == (row, column)]
        check(entry)
    elif not sys.argv[1:]:
        verify(saved)
    else:
        raise SystemExit('Usage: python tools/c4_bgg.py [ROW COLUMN]')
