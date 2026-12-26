"""Certify C4 Hodge edges, BGG ranks and three full multiplicity tables.

The Cartan tables use the graded comparison in data/verification/c4/cartan.md.
The direct BGG checks are independent of that comparison. Coordinates (r,c) have
sheaf degrees (i,j)=(r-c,r+c). We assume the geometric center comparison,
vanishing in negative Hochschild degrees and equivariant Lefschetz.
Run python tools/verify_c4.py to replay and compare the saved evidence.
"""
import json
from pathlib import Path
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import permutations, product
from math import comb, prod

from c4_bgg import ADJOINT, V308, V315, SIGN_EXCLUSIONS, POSITIONS as SAMPLES

N = 16
ZERO = (0, 0, 0, 0)
LITTLE = (1, 2, 2, 1)  # omega_2 = e_1+e_2 in simple roots
FOURTH = (1, 2, 3, 2)  # omega_4 = e_1+e_2+e_3+e_4
RHO = (4, 3, 2, 1)
# A sum of distinct positive roots has coordinates bounded by 8. The
# positive part contributes at most 2c <= 16 more, so balanced base 64 is exact.
BASIS = (1, 64, 64**2, 64**3)
ROOTS = tuple(2*x for x in BASIS) + tuple(
    x + sign*y for i, x in enumerate(BASIS) for y in BASIS[i+1:] for sign in (1, -1))


def unpack(z):
    out = []
    for _ in BASIS:
        x = (z + 32) % 64 - 32
        assert abs(x) <= 24
        out.append(x)
        z = (z-x)//64
    assert z == 0
    return tuple(out)


def length(v):
    """Count positive coroot pairings that are negative."""
    return sum(x < 0 for x in v) + sum(
        (x < y) + (x + y < 0) for i, x in enumerate(v) for y in v[i+1:])


def hodge():
    dist = [0]*(N+1)
    for p in permutations(RHO):
        for signs in product((1, -1), repeat=4):
            dist[length(tuple(x*y for x, y in zip(p, signs)))] += 1
    expected = [1]
    for e in (1, 3, 5, 7):
        expected = [sum(expected[max(0, i-e):i+1]) for i in range(len(expected)+e)]
    assert dist == expected and sum(dist) == 384
    return dist


def to_simple(v):
    a, b, c, d = v
    assert (a+b+c+d) % 2 == 0
    return (a, a+b, a+b+c, (a+b+c+d)//2)


def dimension(w):
    a, b, c, d = w
    lam = (a, b-a, c-b, 2*d-c)
    assert lam[0] >= lam[1] >= lam[2] >= lam[3] >= 0
    def numerator(v):
        return prod(v) * prod(x*x-y*y for i, x in enumerate(v) for y in v[i+1:])
    q, rem = divmod(numerator(tuple(x+y for x, y in zip(lam, RHO))), numerator(RHO))
    assert rem == 0
    return q


def powers(exterior, limit):
    chars = [Counter() for _ in range(limit+1)]
    chars[0][0] = 1
    for alpha in ROOTS:
        for k in (range(limit, 0, -1) if exterior else range(1, limit+1)):
            for z, m in chars[k-1].items():
                chars[k][z+alpha] += m
    for k, char in enumerate(chars):
        assert sum(char.values()) == comb(N if exterior else N+k-1, k)
    return chars


def convolve(a, b, sign=1):
    out = defaultdict(int)
    for u, m in a.items():
        for v, n in b.items():
            out[u+sign*v] += m*n
    return out


def dot_orbit(weight):
    """An independent length calculation by breadth first simple reflections."""
    a, b, c, d = weight
    start = (4+a, 3+b-a, 2+c-b, 1+2*d-c)
    queue = [start]
    depths = {start: 0}
    for v in queue:
        for i in range(4):
            u = list(v)
            if i == 3:
                u[3] = -u[3]
            else:
                u[i], u[i+1] = u[i+1], u[i]
            u = tuple(u)
            if u not in depths:
                depths[u] = depths[v]+1
                queue.append(u)
    assert len(depths) == 384
    return [(k, sum((x-y)*b for x, y, b in zip(v, RHO, BASIS))) for v, k in depths.items()]


def chain_evidence():
    """Borel-Weil-Bott screening groups every regular weight by its dot orbit."""
    ext = powers(True, N)
    sym = powers(False, max(c for r, c in SAMPLES))

    @lru_cache(None)
    def positive(c, h):
        return convolve(sym[c-h], ext[h])

    @lru_cache(None)
    def screen(z):
        shifted = tuple(x+y for x, y in zip(unpack(z), RHO))
        dom = sorted(map(abs, shifted), reverse=True)
        if dom[-1] == 0 or len(set(dom)) != 4:
            return None
        return to_simple(tuple(x-y for x, y in zip(dom, RHO))), length(shifted)

    witnesses = {w: dot_orbit(w) for w in (ZERO, LITTLE, FOURTH)}
    records = []
    for r, c in SAMPLES:
        i, j = r-c, r+c
        # Sym^(c-h)(u) wedge^h(u) wedge^(j-h)(n), with n of negative weights.
        char = Counter()
        for h in range(c+1):
            char.update(convolve(positive(c, h), ext[j-h], -1))
        assert sum(char.values()) == sum(
            comb(N+c-h-1, c-h)*comb(N, h)*comb(N, j-h) for h in range(c+1))
        chains = defaultdict(lambda: [0]*(i+2))
        for z, m in char.items():
            hit = screen(z)
            if hit is not None:
                weight, k = hit
                if k <= i+1:
                    chains[weight][k] += m
        for weight, orbit in witnesses.items():
            independent = [0]*(i+2)
            for k, z in orbit:
                if k <= i+1:
                    independent[k] += char[z]
            assert independent == chains[weight]
        for weight in sorted(chains):
            dims = chains[weight]
            # The BGG cohomology in degree k<i has Hochschild degree k-i<0.
            # Exactness there determines the incoming rank at degree i.
            incoming = 0
            for k in range(i):
                incoming = dims[k]-incoming
                assert 0 <= incoming <= dims[k+1]
            upper = dims[i]-incoming
            lower = max(0, upper-dims[i+1])
            records.append(dict(row=r, column=c, weight=list(weight), dimension=dimension(weight),
                                chain_dimensions=dims, incoming_rank=incoming, lower=lower, upper=upper))
    return records


def reflected(r, c):
    return N-c, N-r


def include_ranks(saved, evidence, bounds):
    """Match the direct ranks to an independent exhaustive character calculation."""
    from c4_bgg import coverage, selected
    assert [(d['row'], d['column']) for d in saved] == SAMPLES
    for cell in saved:
        r, c = cell['row'], cell['column']
        scope = coverage(r, c)
        assert scope == cell['scope']
        expected = sorted((t for t in evidence if (t['row'], t['column']) == (r, c)
                           and t['chain_dimensions'][-2] and selected(t['weight'], scope)),
                          key=lambda t: t['weight'])
        assert len(expected) == len(cell['weights'])
        for t, a in zip(expected, cell['weights']):
            w = tuple(t['weight'])
            assert a['weight'] == t['weight'] and a['dimension'] == t['dimension']
            dims = ([0] + t['chain_dimensions'])[-3:]
            assert a['chain_dimensions'] == dims
            left, right = a['ranks']
            assert left == t['incoming_rank'] and 0 <= right <= dims[-1]
            m = dims[1] - left - right
            assert m == a['multiplicity'] and t['lower'] <= m <= t['upper']
            bounds[r, c, w] = (m, m)


def cartan_tables():
    """Recompute the three entire characters up to exchange of the two variables."""
    import c4_cartan
    import c4_omega2
    import c4_omega2_bound
    import c4_omega4
    import c4_omega4_bound
    assert c4_omega2_bound.bound() == 6
    assert c4_omega4_bound.bound() == 8
    data = []
    for weight, module in ((ZERO, c4_cartan), (LITTLE, c4_omega2), (FOURTH, c4_omega4)):
        table = [[None]*(r+1) for r in range(N+1)]
        for c in range(N//2+1):
            for r in range(c, N-c+1):
                degree = N-r+c
                # The two generation bounds and vanishing in degree 11
                # imply vanishing above 11. Trivial cells are all evaluated.
                if weight != ZERO and degree > 11:
                    m = 0
                else:
                    m = module.cell(r, c)['multiplicity']
                assert m >= 0
                if weight != ZERO and degree == 11:
                    assert m == 0
                for a, b in {(r, c), reflected(r, c)}:
                    assert table[a][b] is None
                    table[a][b] = m
        assert all(type(m) is int for row in table for m in row)
        for c in range(1, N//2+1):
            for r in range(c, N-c+1):
                assert table[r][c] >= table[r-1][c-1]
        total = sum(map(sum, table))
        print('Cartan multiplicity', weight, total, flush=True)
        data.append(dict(weight=list(weight), dimension=dimension(weight),
                         multiplicity=total, table=table))
    assert [x['multiplicity'] for x in data] == [6561, 417, 162]
    assert data == json.loads(RECEIPT.with_name('cartan-multiplicities.json').read_text(encoding='utf-8'))
    import c4_adjoint
    import c4_308
    import c4_315
    import c4_sign
    c4_adjoint.main()
    c4_315.main()
    c4_308.main()
    c4_sign.main()
    tables = {tuple(x['weight']): x['table'] for x in data}
    for weight in (ADJOINT, V308, V315):
        tables[weight] = [[0]*(r+1) for r in range(N+1)]
    return tables


def compute(saved, cartan):
    assert len(set(ROOTS)) == N and dimension(LITTLE) == 27 and dimension(FOURTH) == 42
    assert set(cartan) == {ZERO, LITTLE, FOURTH, ADJOINT, V308, V315}
    assert (dimension(V308), dimension(V315)) == (308, 315)
    assert sorted(map(dimension, SIGN_EXCLUSIONS)) == [330, 594, 594]
    assert dimension(ADJOINT) == 36
    dist = hodge()
    evidence = chain_evidence()
    bounds = {(e['row'], e['column'], tuple(e['weight'])): (e['lower'], e['upper'])
              for e in evidence}
    include_ranks(saved, evidence, bounds)
    for r, d in enumerate(dist):
        bounds[r, 0, ZERO] = (d, d)
    # On each fixed i=r-c, multiplicities increase weakly up to j=16.
    # Reflection preserves the entire G-module. Missing weights in a
    # screened cell have multiplicity zero by exhaustive orbit enumeration.
    table = [[None]*(r+1) for r in range(N+1)]
    propagated, interior = [], []
    totals = Counter()
    inv = nontriv = 0
    sampled = set(SAMPLES) | {(r, 0) for r in range(N+1)}
    for i in range(N+1):
        middle = (N-i)//2
        known = [b for b in range(middle+1) if (i+b, b) in sampled]
        # Every positive sheaf degree has an exhaustive midpoint.
        # For i=0 use the main diagonal theorem directly (sign.md).
        assert i == 0 or middle in known
        weights = sorted({w for r, c, w in bounds if r-c == i} | set(cartan)
                         | (SIGN_EXCLUSIONS if i == 1 else set()))
        for c in range(middle+1):
            r = i+c
            intervals = {}
            for w in weights:
                lo = max(bounds.get((i+b, b, w), (0, 0))[0] for b in known if b <= c)
                hi = min((bounds.get((i+b, b, w), (0, 0))[1] for b in known if b >= c),
                         default=None)
                assert hi is None or lo <= hi
                if w in cartan:
                    # This checks every overlap, including the exact BGG ranks.
                    m = cartan[w][r][c]
                    assert lo <= m and (hi is None or m <= hi), (r, c, w, lo, m, hi)
                    lo = hi = m
                if i == 0:
                    multiplicity = int(w == ZERO)
                    assert lo <= multiplicity and (hi is None or multiplicity <= hi)
                    lo = hi = multiplicity
                if i == 1 and w in SIGN_EXCLUSIONS:
                    # Minimal parabolics force Weyl sign. The longest
                    # element and the two wall orders exclude these weights.
                    assert lo == 0
                    lo = hi = 0
                intervals[w] = (lo, hi)
            for a, b in sorted({(r, c), reflected(r, c)}):
                for w, (lo, hi) in intervals.items():
                    if lo or hi is not None:
                        propagated.append(dict(row=a, column=b, weight=list(w), dimension=dimension(w),
                                               multiplicity_lower_bound=lo, multiplicity_upper_bound=hi))
                    if w == ZERO:
                        inv += lo
                    else:
                        nontriv += lo*dimension(w)
                # The three full tables fix every surviving summand.
                # Injectivity into the midpoint excludes every absent weight.
                assert all(lo == hi for lo, hi in intervals.values())
                parts = []
                for w, (lo, hi) in intervals.items():
                    if lo:
                        totals[w] += lo
                        parts.append(dict(weight=list(w), dimension=dimension(w), multiplicity=lo))
                value = sum(t['dimension']*t['multiplicity'] for t in parts)
                table[a][b] = value
                if b > 0 and a < N:
                    interior.append(dict(row=a, column=b, dimension=value, constituents=parts))
    known_values = [v for row in table for v in row if v is not None]
    assert sum(known_values) == sum(dimension(w)*m for w, m in totals.items())
    assert sum(dist)*2-1 == 767
    assert len(known_values) == 153 and sum(known_values) == 24624
    assert len(SAMPLES) == 54 and len(sampled) == 54+N+1
    assert [table[8][8], table[8][7], table[9][7], table[9][6], table[10][6]] == [1, 4, 10, 20, 35]
    assert table[10][4] == 164 and table[11][5] == 206
    assert all(row[c] is not None for row in table for c in range(min(5, len(row))))
    assert table[11][4] == 496 and table[12][4] == 1451
    assert table[13][3] == 1502 and table[12][3] == 1916
    assert table[12][2] == 991 and table[13][2] == 484
    mults = Counter()
    for e in propagated:
        mults[tuple(e['weight'])] += e['multiplicity_lower_bound']
    assert +mults == Counter({ZERO: 6561, LITTLE: 417, FOURTH: 162})
    assert inv == 6561 and nontriv == 18063
    assert totals == +mults and sum(known_values) == inv+nontriv

    def order(e):
        return (e['row'], e['column'], e.get('weight', []))

    return dict(lie_type='C4', positive_roots=N, weyl_group_order=384,
                root_convention='alpha_i=e_i-e_(i+1) for i<4, alpha_4=2e_4',
                length_distribution=dist, table=table, known_cells=len(known_values), total_cells=153,
                known_dimension_subtotal=sum(known_values),
                representations=[dict(weight=list(w), dimension=dimension(w), multiplicity=m)
                                 for w, m in sorted(totals.items())],
                exact_interior_cells=sorted(interior, key=order),
                exact_nontrivial_cells=[],
                bgg_chain_bounds=sorted(evidence, key=order),
                propagated_multiplicity_bounds=sorted(propagated, key=order),
                invariant_dimension_lower_bound=inv, nontrivial_dimension_lower_bound=nontriv,
                dimension_lower_bound=inv+nontriv)


ROOT = Path(__file__).resolve().parents[1]
RECEIPT = ROOT / 'data/verification/c4/certified-computation.json'


def record(e):
    """Build the complete catalog entry from the verified cells."""
    labels = {ZERO: r'\mathbb{C}',
              LITTLE: r'L\left(\alpha_{1}+2\alpha_{2}+2\alpha_{3}+\alpha_{4}\right)',
              FOURTH: r'L\left(\alpha_{1}+2\alpha_{2}+3\alpha_{3}+2\alpha_{4}\right)'}
    return {
        'id': 'c4-principal', 'lie_type': 'C4', 'm': None, 'block': 'Principal',
        'parabolic_subset': [], 'dimension': e['known_dimension_subtotal'], 'invariant_dimension': 6561,
        'g_action': 'Nontrivial', 'status': 'Completed computation',
        'source': 'BGG ranks, Cartan multiplicities and the diagonal theorem',
        'source_url': 'https://github.com/you-qi2121/small-quantum-group-center/blob/main/data/verification/c4/README.md',
        'table': e['table'],
        'representations': [
            dict(highest_weight_latex=labels[tuple(t['weight'])], multiplicity=t['multiplicity'],
                 dimension=t['dimension']) for t in e['representations']],
        'nontrivial_cells': [
            dict(row=t['row'], column=t['column'], constituents=t['constituents'])
            for t in e['exact_interior_cells'] if any(any(p['weight']) for p in t['constituents'])],
        'known_dimension_subtotal': e['known_dimension_subtotal'],
        'invariant_dimension_lower_bound': e['invariant_dimension_lower_bound'],
        'nontrivial_dimension_lower_bound': e['nontrivial_dimension_lower_bound'],
        'dimension_lower_bound': e['dimension_lower_bound'],
        'local_verification': (
            'All 153 cell totals are exact. The principal block contains 6,561 trivial summands, '
            '417 copies of L(ω₂) of dimension 27 and 162 copies of L(ω₄) of dimension 42. '
            'The adjoint does not occur. The last 25 cells contribute 266 invariant dimensions.'),
        'assumptions': (
            'The fourth simple root is long. '
            'The quantum interpretation assumes odd root order ℓ > 8 and the standard principal-block Springer and Hochschild comparisons. '
            'The calculation uses the graded comparison with the normalized isospectral fiber, including the parabolic trace for minimal parabolics. '
            'The BGG checks use negative Hochschild vanishing and equivariant symplectic Lefschetz.'),
    }


def verify():
    if not __debug__:
        raise RuntimeError('Run the verifier without -O so all checks are enabled.')
    import c4_bgg
    saved = c4_bgg.load()
    assert sum(len(c['weights']) for c in saved) == 354
    e = compute(saved, cartan_tables())
    assert json.loads(RECEIPT.read_text(encoding='utf-8')) == e, 'C4 certificate mismatch'
    records = json.loads((ROOT / 'data/centers.json').read_text(encoding='utf-8'))['records']
    assert [r for r in records if r['id'] == 'c4-principal'] == [record(e)], 'C4 catalog mismatch'
    c4_bgg.verify(saved)
    print('C4 verified. 153 exact totals, 354 BGG weight complexes, dimension 24624.')


if __name__ == '__main__':
    verify()
