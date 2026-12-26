"""Certified B4 principal-block entries and propagated multiplicity bounds (standard library)."""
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
    from b4_bgg import FILE, targets
    cells = json.loads(FILE.read_text(encoding='utf-8'))
    assert [(c['row'],c['column'],c['dimension'] is None) for c in cells] == targets()
    # Keep the first receipt intact. Independently enumerate the character
    # for each additional bidegree before accepting its matrix records.
    initial = {(c['row'],c['column']):c['weights'] for c in result['bgg_chain_bounds']}
    for a,c,_ in targets():
        if (a,c) in initial:
            continue
        ch = character(a,c)
        candidates = sorted({dominant(w)[0] for w in ch if dominant(w)[1]==a-c})
        entries = []
        for weight in candidates:
            left,middle,right = chain_dimensions(ch,a,c,weight)
            entries.append(dict(weight=list(weight),dimension=dimension(weight),
                                chain_dimensions=[left,middle,right],
                                lower=max(0,middle-left-right),upper=middle))
        initial[a,c] = entries
        result['bgg_chain_bounds'].append(dict(row=a,column=c,weights=entries))
    lower = {(e['row'],e['column'],tuple(e['weight'])):e['multiplicity_lower_bound']
             for e in result['propagated_multiplicity_bounds']}
    for cell in cells:
        a,c = cell['row'],cell['column']
        partial = cell['dimension'] is None
        candidates = [x for x in initial[a,c] if not partial or any(x['weight'])]
        assert [w['weight'] for w in cell['weights']] == [x['weight'] for x in candidates]
        constituents = []
        for rec, expected in zip(cell['weights'],candidates):
            w = tuple(rec['weight'])
            assert rec['dimension'] == expected['dimension'] == dimension(w)
            assert rec['chain_dimensions'] == expected['chain_dimensions']
            left,middle,right = rec['chain_dimensions']
            incoming,outgoing = rec['ranks']
            assert 0 <= incoming <= min(left,middle) and 0 <= outgoing <= min(middle,right)
            mult = rec['multiplicity']
            assert mult == middle-incoming-outgoing and mult >= expected['lower']
            for r in range(a,N-c+1):
                key = r,r-a+c,w
                lower[key] = max(lower.get(key,0),mult)
            if mult:
                constituents.append(dict(weight=list(w),multiplicity=mult,dimension=dimension(w)))
        if not partial:
            value = sum(x['multiplicity']*x['dimension'] for x in constituents)
            assert value == cell['dimension']
            for pos in {(a,c),(N-c,N-a)}:
                r,k = pos
                if result['table'][r][k] is not None:
                    assert (a,c)==(2,1) and result['table'][r][k]==value==4
                    continue
                result['table'][r][k] = value
            if (a,c) != (2,1):
                result['exact_interior_cells'].append(dict(row=a,column=c,dimension=value,constituents=constituents))

    # Use negative Hochschild vanishing to check incoming ranks independently.
    from b4_incoming import FILE as incoming_file
    profiles = json.loads(incoming_file.read_text(encoding='utf8'))
    assert [(c['row'],c['column']) for c in profiles]==[
        (r,k) for k in range(1,N//2+1) for r in range(k,N-k+1)]
    for profile in profiles:
        a,c = profile['row'],profile['column']
        entries = {tuple(x['weight']):x for x in profile['weights']}
        if (a,c) in initial:
            assert list(entries)==[tuple(r['weight']) for r in initial[a,c]]
            for item in initial[a,c]:
                w = tuple(item['weight'])
                assert ([0]+entries[w]['chain_dimensions'])[-3:]==item['chain_dimensions']
        for cell in cells:
            if (a,c)==(cell['row'],cell['column']):
                for rec in cell['weights']:
                    assert entries[tuple(rec['weight'])]['incoming_rank']==rec['ranks'][0]
        for w,x in entries.items():
            assert x['lower']<=lower.get((a,c,w),0)<=x['upper']
        for (r,k,w),mult in lower.items():
            if mult and (r,k)==(a,c):
                assert w in entries
    result['incoming_rank_certificate'] = incoming_file.name
    from b4_extension import include
    include(result,profiles,lower)
    # Compare every available exact multiplicity with propagated bounds.
    for a,row in enumerate(result['table']):
        for c,value in enumerate(row):
            if value is not None:
                assert sum(dimension(w)*m for (r,k,w),m in lower.items() if (r,k)==(a,c)) == value
    for cell in cells:
        if cell['dimension'] is None:
            # Unknown trivial multiplicities still obey the middle-space bound.
            a,c = cell['row'],cell['column']
            trivial = next(e for e in initial[a,c] if not any(e['weight']))
            assert trivial['lower'] <= lower[a,c,ZERO] <= trivial['upper']
        for rec in cell['weights']:
            assert lower[cell['row'],cell['column'],tuple(rec['weight'])] == rec['multiplicity']
    result['propagated_multiplicity_bounds'] = [
        dict(row=a,column=c,weight=list(w),multiplicity_lower_bound=m,dimension=dimension(w))
        for (a,c,w),m in sorted(lower.items()) if m]
    inv = sum(m for (a,c,w),m in lower.items() if not any(w))
    nontriv = sum(m*dimension(w) for (a,c,w),m in lower.items() if any(w))
    known = [n for row in result['table'] for n in row if n is not None]
    result.update(known_cells=len(known),known_dimension_subtotal=sum(known),
                  invariant_dimension_lower_bound=inv,nontrivial_dimension_lower_bound=nontriv,
                  dimension_lower_bound=inv+nontriv,higher_certificate=FILE.name)
    assert len(known)==153 and sum(known)==inv+nontriv==13122
    assert inv==6561 and nontriv==6561
    result['dimension']=sum(known)
    result['scope']='All entries determined by Hodge edges, the diagonal theorem, BGG ranks, equivariant Lefschetz and the graded Cartan comparison.'
    return result

def catalog_record(result):
    totals = Counter()
    for rec in result['propagated_multiplicity_bounds']:
        if result['table'][rec['row']][rec['column']] is not None:
            totals[tuple(rec['weight'])] += rec['multiplicity_lower_bound']
    assert sum(dimension(w)*m for w,m in totals.items()) == result['known_dimension_subtotal']
    labels = {ZERO:r'\mathbb{C}', VECTOR:r'L\left(\alpha_{1}+\alpha_{2}+\alpha_{3}+\alpha_{4}\right)',
              ADJOINT:r'L\left(\alpha_{1}+2\alpha_{2}+2\alpha_{3}+2\alpha_{4}\right)'}
    nontrivial = []
    for cell in result['exact_interior_cells']:
        if any(any(t['weight']) for t in cell['constituents']):
            a,c = cell['row'],cell['column']
            for r,k in sorted({(a,c),(N-c,N-a)}):
                nontrivial.append(dict(row=r,column=k,constituents=cell['constituents']))
    nontrivial.sort(key=lambda x:(x['row'],x['column']))
    return {'id':'b4-principal','lie_type':'B4','m':None,'block':'Principal','parabolic_subset':[],
            'dimension':result['dimension'],'invariant_dimension':result['invariant_dimension'],'g_action':'Nontrivial',
            'status':'Completed computation','source':'Hodge–Lefschetz, BGG ranks and graded Cartan comparison',
            'source_url':'https://github.com/you-qi2121/small-quantum-group-center/blob/main/data/verification/b4/README.md',
            'table':result['table'],'representations':[
                dict(highest_weight_latex=labels[w],multiplicity=m,dimension=dimension(w))
                for w,m in sorted(totals.items())],
            'nontrivial_cells':nontrivial,
            'known_dimension_subtotal':result['known_dimension_subtotal'],
            'invariant_dimension_lower_bound':result['invariant_dimension_lower_bound'],
            'nontrivial_dimension_lower_bound':result['nontrivial_dimension_lower_bound'],
            'dimension_lower_bound':result['dimension_lower_bound'],
            'local_verification':f"{result['known_cells']} exact cells. All entries are determined under the stated comparisons. The Cartan calculation gives all trivial and vector multiplicities. Incoming ranks are available for all 64 interior positions up to reflection. The nontrivial summands in column three first occur at (9,3), with two copies of the vector representation. The larger calculations use the successive B₃ and B₂ Levi subgroups, integral composition checks and rational elimination. At (i,j)=(12,14) there are 54 trivial and three vector copies.",
            'assumptions':'Odd root order ell > 8, with the standard Springer/Hochschild comparison. Alpha_4 is short. The two multiplicity tables use the graded Cartan comparison for the normalized isospectral commuting variety. Bounds also use Hodge cohomology, BGG and equivariant symplectic Lefschetz.'}

def verify():
    assert json.loads(INITIAL_RECEIPT.read_text(encoding='utf-8')) == compute_initial()
    from b4_differentials import verify as verify_differentials
    verify_differentials()
    from b4_incoming import verify as verify_incoming
    verify_incoming()
    from b4_bgg import verify as verify_higher
    verify_higher()
    import os
    # In the publication workflow the additional replays run separately.
    if not (sys.platform=='linux' and os.environ.get('GITHUB_ACTIONS')=='true'
            and os.environ.get('B4_EXTENSION_JOB')=='separate'):
        from b4_extension import verify as verify_extension
        verify_extension()
    result = compute()
    assert json.loads(RECEIPT.read_text(encoding='utf-8')) == result
    catalog = json.loads((ROOT/'data/centers.json').read_text(encoding='utf-8'))
    assert next(r for r in catalog['records'] if r['id']=='b4-principal') == catalog_record(result)
    print(f"PASS B4: {result['known_cells']}/153 exact cells; invariant dimension = {result['invariant_dimension']}; nontrivial dimension = {result['nontrivial_dimension_lower_bound']}; full dimension = {result['dimension_lower_bound']}.")
    return result

if __name__ == '__main__':
    if sys.argv[1:] == ['--write']:
        RECEIPT.parent.mkdir(parents=True,exist_ok=True)
        RECEIPT.write_text(json.dumps(compute(),indent=2)+'\n',encoding='utf-8',newline='\n')
    else:
        assert not sys.argv[1:], 'Usage: python tools/verify_b4.py [--write]'
        verify()
