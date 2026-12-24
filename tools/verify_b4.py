"""Exact B4 Hodge edges and rank-free BGG multiplicity bounds (standard library)."""
from collections import Counter, deque
from fractions import Fraction
from functools import cache
from itertools import combinations, combinations_with_replacement, permutations, product
from math import comb, factorial, prod
from pathlib import Path
import json
import sys

ROOT = Path(__file__).resolve().parents[1]
INITIAL_RECEIPT = ROOT / 'data/verification/b4/initial-computation.json'
RECEIPT = ROOT / 'data/verification/b4/certified-computation.json'
RANK, N = 4, 16
# A[i][j] = <alpha_j, alpha_i^vee>; alpha_4 is short.
CARTAN = ((2,-1,0,0),(-1,2,-1,0),(0,-1,2,-1),(0,0,-2,2))
ZERO, VECTOR, ADJOINT = (0,0,0,0), (1,1,1,1), (1,2,2,2)

def add(a,b): return tuple(x+y for x,y in zip(a,b))
def negative(a): return tuple(-x for x in a)
def simple(e): return tuple(sum(e[:k+1]) for k in range(RANK))
def euclidean(a): return tuple(a[k]-(a[k-1] if k else 0) for k in range(RANK))

@cache
def roots():
    units = [tuple(int(i==k) for k in range(RANK)) for i in range(RANK)]
    result = list(units)
    for i,j in combinations(range(RANK),2):
        result.extend([add(units[i],units[j]),add(units[i],negative(units[j]))])
    assert len(set(result)) == N
    return tuple(result)

def act(w, v):
    p, signs = w
    out = [0]*RANK
    for k in range(RANK): out[p[k]] = signs[k]*v[k]
    return tuple(out)

@cache
def signed_weyl():
    positives = set(roots())
    negatives = {negative(r) for r in positives}
    result = []
    for p in permutations(range(RANK)):
        for signs in product((-1,1),repeat=RANK):
            w = p, signs
            images = {act(w,r) for r in positives}
            assert images <= positives | negatives
            result.append((w,len(images & negatives)))
    assert len(result) == 2**RANK * factorial(RANK)
    return tuple(result)

def reflection_lengths():
    identity = tuple(tuple(int(i==j) for i in range(RANK)) for j in range(RANK))
    result, queue = {identity:0}, deque([identity])
    while queue:
        w = queue.popleft()
        for i in range(RANK):
            next_w = tuple(tuple(col[k]-CARTAN[i][j]*w[i][k] for k in range(RANK))
                           for j,col in enumerate(w))
            if next_w not in result:
                result[next_w] = result[w]+1
                queue.append(next_w)
    return result

@cache
def exterior_characters():
    chars = [Counter({ZERO:1})]+[Counter() for _ in range(N)]
    for used, root in enumerate(roots(),1):
        for degree in range(used,0,-1):
            chars[degree].update({add(w,negative(root)):m for w,m in chars[degree-1].items()})
    assert all(sum(ch.values()) == comb(N,k) for k,ch in enumerate(chars))
    return chars

@cache
def horizontal(column,h):
    sym = Counter()
    for factors in combinations_with_replacement(roots(),column-h):
        sym[tuple(sum(r[k] for r in factors) for k in range(RANK))] += 1
    result = Counter()
    for w,m in sym.items():
        for v,n in exterior_characters()[h].items():
            result[add(w,negative(v))] += m*n
    return result

def character(row,column):
    result = Counter()
    j = row+column
    for h in range(column+1):
        for w,m in horizontal(column,h).items():
            for v,n in exterior_characters()[j-h].items():
                result[add(w,v)] += m*n
    expected = sum(comb(N+column-h-1,column-h)*comb(N,h)*comb(N,j-h)
                   for h in range(column+1))
    assert sum(result.values()) == expected
    return result

RHO2 = (7,5,3,1)  # Twice rho, in orthonormal coordinates: no rounding.

@cache
def dominant(weight):
    # BWB screening via simple reflections, independent of signed permutation enumeration.
    rho = simple(RHO2)
    shifted = [2*x+r for x,r in zip(simple(weight),rho)]
    degree = 0
    while True:
        labels = [sum(a*b for a,b in zip(row,shifted)) for row in CARTAN]
        index = next((i for i,v in enumerate(labels) if v<0),None)
        if index is None:
            if 0 in labels: return None,None
            assert all((x-r)%2==0 for x,r in zip(shifted,rho))
            return tuple((x-r)//2 for x,r in zip(shifted,rho)),degree
        shifted[index] -= labels[index]
        degree += 1

def chain_dimensions(ch, row, column, weight):
    shifted = tuple(2*x+r for x,r in zip(euclidean(weight),RHO2))
    i = row-column
    counts = [0,0,0]
    for w,degree in signed_weyl():
        if i-1 <= degree <= i+1:
            doubled = tuple(x-r for x,r in zip(act(w,shifted),RHO2))
            assert all(x%2==0 for x in doubled)
            counts[degree-i+1] += ch[tuple(x//2 for x in doubled)]
    return counts

def dimension(weight):
    wt = euclidean(weight)
    value = prod(Fraction(sum((2*x+r)*a for x,r,a in zip(wt,RHO2,root)),
                          sum(r*a for r,a in zip(RHO2,root))) for root in roots())
    assert value.denominator == 1
    return value.numerator

def brute_character(row,column):
    """Independent monomial enumeration for the key column-one witnesses."""
    assert column == 1
    result = Counter()
    for degree in (row+1,row):
        for subset in combinations(roots(),degree):
            vertical = tuple(-sum(r[k] for r in subset) for k in range(RANK))
            for root in roots(): result[add(root,vertical)] += 1
    return result

def compute_initial():
    weyl = signed_weyl()
    counts = Counter(length for _,length in weyl)
    distribution = [counts[k] for k in range(N+1)]
    assert counts == Counter(reflection_lengths().values())
    assert counts == Counter(map(sum,product(*(range(e+1) for e in (1,3,5,7)))))
    assert distribution == distribution[::-1]
    # Check the two group constructions element-by-element, not just by histogram.
    simple_roots = [euclidean(tuple(int(k==i) for k in range(RANK))) for i in range(RANK)]
    matrices = {tuple(simple(act(w,root)) for root in simple_roots):length for w,length in weyl}
    assert matrices == reflection_lengths()
    assert dimension(ZERO)==1 and dimension(VECTOR)==9 and dimension(ADJOINT)==36

    table = [[None]*(r+1) for r in range(N+1)]
    for i,mult in enumerate(distribution):
        table[i][0] = table[N][N-i] = mult
    lower = {}
    def propagate(row,col,weight,mult):
        assert row+col <= N
        for r in range(row,N-col+1):
            key = r,r-row+col,weight
            lower[key] = max(lower.get(key,0),mult)
    for i,mult in enumerate(distribution): propagate(i,0,ZERO,mult)
    cells = []
    for col in (1,2):
        for row in range(col,N-col+1):
            ch = character(row,col)
            candidates = {dominant(w)[0] for w in ch if dominant(w)[1]==row-col}
            entries = []
            for weight in sorted(candidates):
                previous,middle,following = chain_dimensions(ch,row,col,weight)
                bound = max(0,middle-previous-following)
                entries.append({'weight':list(weight),'dimension':dimension(weight),
                                'chain_dimensions':[previous,middle,following],
                                'lower':bound,'upper':middle})
                if bound: propagate(row,col,weight,bound)
            cells.append({'row':row,'column':col,'weights':entries})
    # Independently enumerate each exterior basis at all positive column-one witnesses.
    for row in (11,12,13,14,15):
        assert brute_character(row,1) == character(row,1)
    for cell in cells:
        row,col = cell['row'],cell['column']
        bounds = {tuple(e['weight']):e for e in cell['weights']}
        for (r,c,weight),mult in lower.items():
            if (r,c)==(row,col): assert weight in bounds and mult<=bounds[weight]['upper']
    witness = next(c for c in cells if (c['row'],c['column'])==(13,1))
    assert next(e for e in witness['weights'] if tuple(e['weight'])==VECTOR)['chain_dimensions']==[0,3,0]
    known = [v for row in table for v in row if v is not None]
    propagated = [{'row':r,'column':c,'weight':list(w),'multiplicity_lower_bound':m,
                   'dimension':dimension(w)} for (r,c,w),m in sorted(lower.items()) if m]
    invariant = sum(e['multiplicity_lower_bound'] for e in propagated if not any(e['weight']))
    nontrivial = sum(e['multiplicity_lower_bound']*e['dimension'] for e in propagated if any(e['weight']))
    return {'lie_type':'B4','root_convention':'alpha_i=e_i-e_(i+1) for i<4; alpha_4=e_4',
            'cartan_matrix':[list(r) for r in CARTAN],'coxeter_number':8,'positive_roots':N,
            'weyl_group_order':len(weyl),'weyl_exponents':[1,3,5,7],
            'length_distribution':distribution,'known_cells':len(known),'total_cells':153,
            'known_dimension_subtotal':sum(known),'table':table,'bgg_chain_bounds':cells,
            'propagated_multiplicity_bounds':propagated,
            'hodge_lefschetz_invariant_lower_bound':sum((N-i+1)*d for i,d in enumerate(distribution)),
            'invariant_dimension_lower_bound':invariant,'nontrivial_dimension_lower_bound':nontrivial,
            'dimension_lower_bound':invariant+nontrivial,
            'scope':'Exact Hodge edges and reflected edges; BGG chain dimensions in columns 1 and 2, with rank-free multiplicity bounds and Lefschetz propagation. No differential ranks computed; interior full dimensions remain unknown.'}

def compute():
    result = compute_initial()
    certificate = json.loads((RECEIPT.parent/'differential-certificate.json').read_text(encoding='utf-8'))
    assert certificate['prime'] == 1000003
    expected_cells = []
    for col in (1,2,3):
        ch = character(col,col)
        candidates = {dominant(w)[0] for w in ch if dominant(w)[1] == 0}
        records = [r for r in certificate['degree_zero'] if r['column'] == col]
        assert {tuple(r['weight']) for r in records} == candidates
        assert len(records) == len(candidates)
        for record in records:
            weight = tuple(record['weight'])
            size = ch[euclidean(weight)]
            assert record['source_dimension'] == size
            assert size-record['rank_mod_prime'] == record['kernel_upper_bound'] == (1 if weight == ZERO else 0)
        expected_cells.append({'row':col,'column':col,'dimension':1,'constituents':[{'weight':[0,0,0,0],'multiplicity':1,'dimension':1}]})
    for col in (1,2):
        row = col+1
        ch = character(row,col)
        candidates = {dominant(w)[0] for w in ch if dominant(w)[1] == 1}
        records = [r for r in certificate['degree_one'] if (r['row'],r['column']) == (row,col)]
        assert {tuple(r['weight']) for r in records} == candidates
        assert len(records) == len(candidates)
        for record in records:
            weight = tuple(record['weight'])
            previous,middle,following = chain_dimensions(ch,row,col,weight)
            a,b = record['incoming'],record['outgoing']
            assert a['source_dimension'] == previous and b['source_dimension'] == middle
            assert 0 <= a['rank_mod_prime'] <= min(previous,middle)
            assert 0 <= b['rank_mod_prime'] <= min(middle,following)
            assert middle-a['rank_mod_prime']-b['rank_mod_prime'] == record['upper'] == (4 if weight == ZERO else 0)
        expected_cells.append({'row':row,'column':col,'dimension':4,'constituents':[{'weight':[0,0,0,0],'multiplicity':4,'dimension':1}]})
    assert certificate['exact_cells'] == expected_cells
    for cell in expected_cells:
        a,b = cell['row'],cell['column']
        for row,col in {(a,b),(N-b,N-a)}:
            assert result['table'][row][col] is None
            result['table'][row][col] = cell['dimension']
    known = [v for row in result['table'] for v in row if v is not None]
    result['known_cells'],result['known_dimension_subtotal'] = len(known),sum(known)
    result['differential_certificate'] = 'differential-certificate.json'
    result['exact_interior_cells'] = expected_cells
    result['scope'] = '33 exact Hodge/Lefschetz edge cells plus 10 certified interior cells, including reflections. Degree-zero and degree-one integral BGG matrices and modular rank bounds are replayed by the verifier. The initial 28 chain-space calculations and propagated nontrivial bounds remain valid; other full dimensions are unknown.'
    assert result['known_cells'] == 43 and result['known_dimension_subtotal'] == 789
    return result

def catalog_record(result):
    return {'id':'b4-principal','lie_type':'B4','m':None,'block':'Principal','parabolic_subset':[],
            'dimension':None,'invariant_dimension':None,'g_action':'Nontrivial',
            'status':'Partial computation','source':'Hodge–Lefschetz, BGG chain bounds and certified differential ranks',
            'source_url':'https://github.com/you-qi2121/small-quantum-group-center/blob/main/data/verification/b4/README.md',
            'table':result['table'],'representations':[{'highest_weight_latex':r'\mathbb{C}',
                  'multiplicity':result['known_dimension_subtotal'],'dimension':1}],
            'known_dimension_subtotal':result['known_dimension_subtotal'],
            'invariant_dimension_lower_bound':result['invariant_dimension_lower_bound'],
            'nontrivial_dimension_lower_bound':result['nontrivial_dimension_lower_bound'],
            'dimension_lower_bound':result['dimension_lower_bound'],
            'local_verification':'43 exact cells: 33 Hodge/Lefschetz edge cells and 10 interior cells from certified BGG differential ranks and reflection. Integral matrices, d1*d0=0, modular ranks, exhaustive candidate weights and geometric lower bounds are checked by the replay. The 9-dimensional module still has multiplicity exactly 3 at (i,j)=(12,14); other full interior dimensions remain unknown.',
            'assumptions':'Odd root order ell > 8, with the standard Springer/Hochschild comparison. Alpha_4 is short. Bounds use Hodge cohomology, the BGG resolution and G-equivariant symplectic Lefschetz; no conjectural affine Springer dimension is used.'}

def verify():
    assert json.loads(INITIAL_RECEIPT.read_text(encoding='utf-8')) == compute_initial()
    from b4_differentials import verify as verify_differentials
    verify_differentials()
    result = compute()
    assert json.loads(RECEIPT.read_text(encoding='utf-8')) == result
    catalog = json.loads((ROOT/'data/centers.json').read_text(encoding='utf-8'))
    assert next(r for r in catalog['records'] if r['id']=='b4-principal') == catalog_record(result)
    print(f"PASS B4: {result['known_cells']}/153 exact cells; invariant dimension >= {result['invariant_dimension_lower_bound']}; nontrivial dimension >= {result['nontrivial_dimension_lower_bound']}; full dimension >= {result['dimension_lower_bound']}.")
    return result

if __name__ == '__main__':
    if sys.argv[1:] == ['--write']:
        RECEIPT.parent.mkdir(parents=True,exist_ok=True)
        RECEIPT.write_text(json.dumps(compute(),indent=2)+'\n',encoding='utf-8',newline='\n')
    else:
        assert not sys.argv[1:], 'Usage: python tools/verify_b4.py [--write]'
        verify()
