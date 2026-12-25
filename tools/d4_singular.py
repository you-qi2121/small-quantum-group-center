"""BGG computation for standard singular D4 blocks, in Bourbaki numbering."""
from collections import Counter
from functools import cache
from itertools import combinations, permutations, product
from math import comb
from pathlib import Path
import json
import sys

from orthogonal_coefficients import coefficients
from rank_four_bgg import resolution
from verify_d4_f4_edges import CARTAN, representation_dimension, weyl_lengths, positive_coroots

N = 12
RHO2 = (6,4,2,0)
ZERO = (0,0,0,0)
ROOT = Path(__file__).resolve().parents[1]
DIRECTORY = ROOT/'data/verification/d4-singular'
FAMILIES = ('1','2','12','13','123','134','1234')

def add(x,y):
    return tuple(a+b for a,b in zip(x,y))

def negative(x):
    return tuple(-a for a in x)

def simple(x):
    a,b,c,d = x
    assert sum(x)%2 == 0
    return a,a+b,(a+b+c-d)//2,sum(x)//2

def euclidean(x):
    a,b,c,d = x
    return a,b-a,c+d-b,d-c

def reflect(i,x):
    y = list(x)
    if i == 3:
        y[2],y[3] = -x[3],-x[2]
    else:
        y[i],y[i+1] = x[i+1],x[i]
    return tuple(y)

def act(w,x):
    p,s = w
    return tuple(x[i]*c for i,c in zip(p,s))

def dimension(weight):
    return representation_dimension('D4',weight)

ROOTS = tuple(sorted(map(euclidean,positive_coroots('D4'))))
assert len(ROOTS)==N and tuple(map(sum,zip(*ROOTS)))==RHO2
BASE = tuple(euclidean(tuple(int(i==j) for j in range(4))) for i in range(4))

@cache
def signed_weyl():
    lengths = weyl_lengths(CARTAN['D4'])
    group = []
    for p in permutations(range(4)):
        for s in product((-1,1), repeat=4):
            if s.count(-1)%2:
                continue
            w = (p,s)
            length = sum(act(w,r) not in ROOTS for r in ROOTS)
            assert length == lengths[tuple(simple(act(w,r)) for r in BASE)]
            group.append((w,length))
    assert len(lengths)==len(group)==192
    return group

def edge(J):
    indices = [int(i)-1 for i in J]
    counts = Counter(l for w,l in signed_weyl() if all(act(w,BASE[i]) in ROOTS for i in indices))
    levi = Counter(l for w,l in signed_weyl()
                   if all(act(w,r) in ROOTS for r in radical(J)))
    assert Counter(l for w,l in signed_weyl()) == Counter(
        a+b for a in counts.elements() for b in levi.elements())
    n = len(radical(J))
    assert max(counts)==n
    values = [counts[i] for i in range(n+1)]
    assert values==values[::-1]
    return values

def radical(J):
    return tuple(r for r in ROOTS if any(c and str(i) not in J for i,c in enumerate(simple(r),1)))

def root_matrix(x):
    i,j = [k for k,a in enumerate(x) if a]
    assert x[i]==1
    if x[j]==-1:
        return {(i,j):1,(j+4,i+4):-1}
    return {(i,j+4):1,(j,i+4):-1}

def module(J):
    pos = radical(J)
    levi = tuple(r for r in ROOTS if r not in pos)
    weights, matrices = [],[]
    for part in (pos,levi):
        mats = list(map(root_matrix,part))
        matrices.extend(mats)
        matrices.extend({(j,i):v for (i,j),v in m.items()} for m in mats)
        weights.extend(part)
        weights.extend(map(negative,part))
    weights.extend([ZERO]*4)
    matrices.extend({(i,i):1,(i+4,i+4):-1} for i in range(4))
    d = coefficients(sys.modules[__name__],pos,matrices,weights)
    n = len(pos)
    for i in range(28):
        for j in range(28):
            terms = d.lie(i,j)
            if i>=n and n<=j<2*n:
                assert all(n<=k<2*n for k,c in terms)
    for t in d.basis(1,1,ZERO):
        for f,g in product(d.SIMPLES,repeat=2):
            diff = Counter(d.apply(f,d.apply(g,{t:1})))
            diff.subtract(d.apply(g,d.apply(f,{t:1})))
            for h,c in d.lie(f,g):
                diff.subtract(d.apply(h,{t:c}))
            assert not any(diff.values())
    return d

@cache
def dominant(x):
    y = add(x,(3,2,1,0))
    degree = 0
    while True:
        a,b,c,d = y
        labels = (a-b,b-c,c-d,c+d)
        if 0 in labels:
            return None,None
        if min(labels)>0:
            return simple(add(y,(-3,-2,-1,0))),degree
        y = reflect(labels.index(min(labels)),y)
        degree += 1

def chain_dimensions(ch,row,col,weight):
    x = add(euclidean(weight),(3,2,1,0))
    out = [0]*3
    for w,l in signed_weyl():
        k = l-row+col+1
        if 0<=k<3:
            out[k] += ch[add(act(w,x),(-3,-2,-1,0))]
    return out

# Encode weights using four base-32 digits for sparse convolution. The
# absolute value of every coordinate is at most 6+5 on the half-table.
def pack(x):
    return sum(c*32**i for i,c in enumerate(x))

def unpack(z):
    return tuple(((z>>(5*i))&31)-16 for i in range(4))

def convolve(a,b):
    out = Counter()
    for v,m in a.items():
        for w,k in b.items():
            out[v+w] += m*k
    return out

@cache
def exterior(J,k):
    return Counter(map(sum,combinations(map(pack,radical(J)),k)))

@cache
def horizontal(J,col,h):
    from itertools import combinations_with_replacement
    symmetric = Counter(map(sum,combinations_with_replacement(map(pack,radical(J)),col-h)))
    return convolve(symmetric,exterior(J,h))

def character(J,row,col):
    n = len(radical(J))
    assert 0<=col<=row and row+col<=n
    ch = Counter()
    for h in range(col+1):
        vertical = {pack((16,)*4)-w:m for w,m in exterior(J,row+col-h).items()}
        ch.update(convolve(horizontal(J,col,h),vertical))
    result = Counter({unpack(z):m for z,m in ch.items()})
    assert sum(result.values())==sum(comb(n+col-h-1,col-h)*comb(n,h)*comb(n,row+col-h)
                                     for h in range(col+1))
    return result

def cases(J):
    n = len(radical(J))
    for col in range(1,n//2+1):
        for row in range(col,n-col+1):
            yield row,col

def candidates(ch,row,col):
    return sorted({dominant(x)[0] for x in ch if dominant(x)[1]==row-col})

def engine(J):
    return resolution(sys.modules[__name__],module(J),reflect)


def calculate(J):
    g = engine(J)
    for row,col in cases(J):
        ch = character(J,row,col)
        weights = candidates(ch,row,col)
        result = [g.certify(row,col,w,ch,True) for w in weights]
        print(f'D4 J={J} ({row},{col})',[(r['weight'],r['multiplicity']) for r in result
                                         if r['multiplicity']],flush=True)
        yield result

def receipt(J, results):
    cells = []
    for (a,b),records in zip(cases(J), results, strict=True):
        ch = character(J,a,b)
        assert [tuple(x['weight']) for x in records]==candidates(ch,a,b)
        for x in records:
            w = tuple(x['weight'])
            left,middle,right = chain_dimensions(ch,a,b,w)
            assert x['chain_dimensions']==[left,middle,right]
            assert x['dimension']==dimension(w)
            incoming,outgoing = x['ranks']
            assert 0<=incoming<=min(left,middle) and 0<=outgoing<=min(middle,right)
            assert x['multiplicity']==middle-incoming-outgoing>=0
        cells.append(dict(row=a,column=b,weights=records))
    return dict(parabolic_subset=list(map(int,J)),length_distribution=edge(J),cells=cells)

def permute(weight,perm):
    out = [0]*4
    for i,k in enumerate(perm):
        out[k-1] = weight[i]
    return tuple(out)

def orbit(J):
    for p,q,r in permutations((1,3,4)):
        perm = (p,2,q,r)
        assert all(CARTAN['D4'][a-1][b-1]==CARTAN['D4'][i][j]
                   for i,a in enumerate(perm) for j,b in enumerate(perm))
        yield ''.join(sorted(str(perm[int(i)-1]) for i in J)),perm

def label(w):
    if w==ZERO:
        return r'\mathbb{C}'
    terms = [(str(c) if c>1 else '')+r'\alpha_{'+str(k)+'}' for k,c in enumerate(w,1) if c]
    return r'L\left('+'+'.join(terms)+r'\right)'

def decomposition(J,perm,data):
    distribution = edge(J)
    assert distribution==data['length_distribution']
    n = len(distribution)-1
    parts = {}
    for i,value in enumerate(distribution):
        parts[i,0] = parts[n,n-i] = Counter({ZERO:value})
    for cell in data['cells']:
        a,b = cell['row'],cell['column']
        part = Counter()
        for x in cell['weights']:
            w = permute(x['weight'],perm)
            assert dimension(w)==x['dimension']
            if x['multiplicity']:
                part[w] = x['multiplicity']
        for pos in {(a,b),(n-b,n-a)}:
            assert pos not in parts
            parts[pos] = part
    assert len(parts)==(n+1)*(n+2)//2
    for a,b in parts:
        assert parts[a,b]==parts[n-b,n-a]
        if a+b<n:
            assert parts[a,b]<=parts[a+1,b+1]
    return parts

def record(J,source,parts):
    n = len(radical(J))
    table = [[sum(m*dimension(w) for w,m in parts[a,b].items())
              for b in range(a+1)] for a in range(n+1)]
    modules = Counter()
    marked = []
    for (a,b),part in sorted(parts.items()):
        modules.update(part)
        if any(any(w) for w in part):
            marked.append(dict(row=a,column=b,constituents=[
                dict(weight=list(w),multiplicity=m,dimension=dimension(w)) for w,m in sorted(part.items())]))
    dim = sum(map(sum,table))
    assert dim==sum(m*dimension(w) for w,m in modules.items())
    direct = (f'Triality transports the computation for J = {{{", ".join(source)}}}, '
              'including its highest weights. ' if source!=J else '')
    method = (f'Hodge edges and {len(list(cases(source)))} interior BGG calculations with exact '
              'rational ranks determine the table by symplectic Lefschetz reflection.'
              if n else 'The flag variety is a point. Its sole entry is the trivial representation.')
    entry = dict(id='d4-j'+'-'.join(J),lie_type='D4',m=None,block='Singular',
                 parabolic_subset=list(map(int,J)),dimension=dim,invariant_dimension=modules[ZERO],
                 g_action='Nontrivial' if marked else 'Trivial',status='Completed computation',
                 source='Parabolic Hodge cohomology, BGG ranks and Lefschetz reflection',
                 source_url='https://github.com/you-qi2121/small-quantum-group-center/blob/main/data/verification/d4-singular/README.md',
                 table=table,representations=[dict(highest_weight_latex=label(w),multiplicity=m,dimension=dimension(w))
                                              for w,m in sorted(modules.items())],
                 local_verification=direct+method,
                 assumptions='Prime root order ℓ > 6 under the parabolic Springer comparison of Lachowska–Qi II. Node 2 is central.')
    if marked:
        entry['nontrivial_cells'] = marked
    return entry

def catalog(evidence):
    result = {}
    for source in FAMILIES:
        data = evidence[source]
        assert data==receipt(source,(c['weights'] for c in data['cells']))
        for J,perm in orbit(source):
            parts = decomposition(J,perm,data)
            entry = record(J,source,parts)
            assert result.setdefault(J,entry)==entry
    assert set(result)=={''.join(s) for k in range(1,5) for s in combinations('1234',k)}
    return [result[j] for j in sorted(result,key=lambda j:(len(j),j))]

def load():
    return {j:json.loads((DIRECTORY/f'j{j}.json').read_text(encoding='utf8')) for j in FAMILIES}

def verify_family(J,write=False):
    data = receipt(J,calculate(J))
    filename = DIRECTORY/f'j{J}.json'
    if write:
        DIRECTORY.mkdir(parents=True,exist_ok=True)
        filename.write_text(json.dumps(data,indent=2)+'\n',encoding='utf8',newline='\n')
    else:
        assert data==json.loads(filename.read_text(encoding='utf8'))
    print(f'PASS D4 J={J} with {len(data["cells"])} interior calculations.',flush=True)

def controls():
    # Independent of triality transport, recompute two further parabolics
    # and the known nontrivial principal-block cell.
    for J,a,b,trivial,adjoint in [('',10,2,63,4),('3',8,2,42,3),('124',4,2,2,1)]:
        g = engine(J)
        ch = character(J,a,b)
        answer = {w:g.certify(a,b,w,ch,True)['multiplicity'] for w in candidates(ch,a,b)}
        assert {w:m for w,m in answer.items() if m}=={ZERO:trivial,(1,2,1,1):adjoint}

def verify():
    import os
    if os.environ.get('GITHUB_ACTIONS')=='true' and sys.platform=='linux':
        from concurrent.futures import ProcessPoolExecutor
        with ProcessPoolExecutor(max_workers=3) as pool:
            list(pool.map(verify_family,FAMILIES))
    else:
        for j in FAMILIES:
            verify_family(j)
    controls()
    records = json.loads((ROOT/'data/centers.json').read_text(encoding='utf8'))['records']
    assert [r for r in records if r['lie_type']=='D4' and r['block']=='Singular']==catalog(load())
    print('PASS all 15 D4 standard singular parabolic records.')

if __name__=='__main__':
    if sys.argv[1:]==['--write']:
        for j in FAMILIES:
            verify_family(j,write=True)
    else:
        assert not sys.argv[1:]
        verify()
