"""Exact BGG calculations for every nonempty standard C3 stabilizer."""
from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import combinations, combinations_with_replacement, permutations, product
from math import comb, prod
from pathlib import Path
import json
import sys

from orthogonal_coefficients import coefficients
from rank_four_bgg import resolution

ROOT = Path(__file__).resolve().parents[1]
FILE = ROOT/'data/verification/c3-singular/ranks.json'
N = 9
RHO2 = (6,4,2)
ZERO = (0,0,0)
BASE = ((1,-1,0),(0,1,-1),(0,0,2))
SUBSETS = [''.join(s) for k in range(1,4) for s in combinations('123',k)]

def simple(x):
    assert sum(x)%2==0
    return x[0],x[0]+x[1],sum(x)//2

def euclidean(w):
    a,b,c = w
    return a,b-a,2*c-b

def negative(x):
    return tuple(-v for v in x)

def add(x,y):
    return tuple(a+b for a,b in zip(x,y))

def reflect(i,x):
    y = list(x)
    if i==2:
        y[i] *= -1
    else:
        y[i],y[i+1] = y[i+1],y[i]
    return tuple(y)

def act(w,x):
    p,s = w
    return tuple(x[i]*c for i,c in zip(p,s))

ROOTS = tuple(sorted({act((p,s),x) for p in permutations(range(3))
                      for s in product([-1,1],repeat=3) for x in BASE
                      if min(simple(act((p,s),x)))>=0}))
assert len(ROOTS)==N and tuple(map(sum,zip(*ROOTS)))==RHO2

@cache
def signed_weyl():
    group = []
    for w in product(permutations(range(3)),product([-1,1],repeat=3)):
        length = sum(act(w,r) not in ROOTS for r in ROOTS)
        group.append((w,length))
    assert Counter(l for w,l in group)==Counter(map(sum,product(range(2),range(4),range(6))))
    return group

@cache
def dimension(weight):
    x = euclidean(weight)
    assert x[0]>=x[1]>=x[2]>=0
    shifted = tuple(2*k+r for k,r in zip(x,RHO2))
    def dot(u,v):
        return sum(a*b for a,b in zip(u,v))
    value = prod(Fraction(dot(shifted,r),dot(RHO2,r)) for r in ROOTS)
    assert value.denominator==1
    return value.numerator

def radical(J):
    return tuple(r for r in ROOTS if any(k and str(i) not in J for i,k in enumerate(simple(r),1)))

def edge(J):
    pos = radical(J)
    dist = Counter(l for w,l in signed_weyl()
                   if all(act(w,BASE[int(i)-1]) in ROOTS for i in J))
    levi = [l for w,l in signed_weyl() if all(act(w,r) in ROOTS for r in pos)]
    assert Counter(a+b for a in dist.elements() for b in levi)==Counter(l for w,l in signed_weyl())
    assert max(dist)==len(pos)
    result = [dist[i] for i in range(len(pos)+1)]
    assert result==result[::-1]
    return result

def root_matrix(x):
    support = [i for i,v in enumerate(x) if v]
    if len(support)==1:
        i, = support
        assert x[i]==2
        return {(i,i+3):1}
    i,j = support
    if x[j]==-1:
        return {(i,j):1,(j+3,i+3):-1}
    return {(i,j+3):1,(j,i+3):1}

def module(J):
    pos = radical(J)
    weights,matrices = [],[]
    for part in (pos,tuple(x for x in ROOTS if x not in pos)):
        mats = list(map(root_matrix,part))
        matrices.extend(mats)
        matrices.extend({(j,i):v for (i,j),v in m.items()} for m in mats)
        weights.extend(part)
        weights.extend(map(negative,part))
    matrices.extend({(i,i):1,(i+3,i+3):-1} for i in range(3))
    weights.extend([ZERO]*3)
    d = coefficients(sys.modules[__name__],pos,matrices,weights)
    n = len(pos)
    for i,j in product(range(21),repeat=2):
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
    y = add(x,(3,2,1))
    degree = 0
    while True:
        a,b,c = y
        labels = (a-b,b-c,c)
        if 0 in labels:
            return None,None
        if min(labels)>0:
            return simple(add(y,(-3,-2,-1))),degree
        y = reflect(labels.index(min(labels)),y)
        degree += 1

def chain_dimensions(ch,row,col,weight):
    x = add(euclidean(weight),(3,2,1))
    result = [0,0,0]
    for w,l in signed_weyl():
        k = l-row+col+1
        if 0<=k<3:
            result[k] += ch[add(act(w,x),(-3,-2,-1))]
    return result

@cache
def power(J,k,symmetric=False):
    choose = combinations_with_replacement if symmetric else combinations
    return Counter(tuple(map(sum,zip(ZERO,*mon))) for mon in choose(radical(J),k))

def character(J,a,b):
    ch = Counter()
    n = len(radical(J))
    for h in range(b+1):
        horizontal = Counter()
        for s,p in power(J,b-h,True).items():
            for t,q in power(J,h).items():
                horizontal[add(s,t)] += p*q
        for v,m in power(J,a+b-h).items():
            for u,k in horizontal.items():
                ch[add(u,negative(v))] += k*m
    assert sum(ch.values())==sum(comb(n+b-h-1,b-h)*comb(n,h)*comb(n,a+b-h)
                                 for h in range(b+1))
    return ch

def cases(J):
    n = len(radical(J))
    return [(a,b) for b in range(1,n//2+1) for a in range(b,n-b+1)]

def calculate(J):
    engine = resolution(sys.modules[__name__],module(J),reflect)
    cells = []
    for a,b in cases(J):
        ch = character(J,a,b)
        weights = sorted({dominant(x)[0] for x in ch if dominant(x)[1]==a-b})
        records = [engine.certify(a,b,w,ch) for w in weights]
        cells.append(dict(row=a,column=b,weights=records))
    return dict(parabolic_subset=list(map(int,J)),length_distribution=edge(J),cells=cells)

def parts(J,data):
    n = len(radical(J))
    assert data['parabolic_subset']==list(map(int,J))
    assert data['length_distribution']==edge(J)
    entries = {}
    for i,v in enumerate(edge(J)):
        entries[i,0] = entries[n,n-i] = Counter({ZERO:v})
    for (a,b),cell in zip(cases(J),data['cells'],strict=True):
        assert (a,b)==(cell['row'],cell['column'])
        part = Counter()
        for r in cell['weights']:
            w = tuple(r['weight'])
            assert dimension(w)==r['dimension']
            assert r['chain_dimensions'][1]-sum(r['ranks'])==r['multiplicity']>=0
            if r['multiplicity']:
                part[w] = r['multiplicity']
        entries[a,b] = entries[n-b,n-a] = part
    assert len(entries)==(n+1)*(n+2)//2
    for a,b in entries:
        if a+b<n:
            assert entries[a,b]<=entries[a+1,b+1]
    return entries

def label(w):
    if w==ZERO:
        return r'\mathbb{C}'
    terms = [(str(c) if c>1 else '')+r'\alpha_{'+str(k)+'}' for k,c in enumerate(w,1) if c]
    return r'L\left('+'+'.join(terms)+r'\right)'

def record(J,data):
    entries = parts(J,data)
    n = len(radical(J))
    table = [[sum(m*dimension(w) for w,m in entries[a,b].items()) for b in range(a+1)]
             for a in range(n+1)]
    modules = Counter()
    marked = []
    for (a,b),part in sorted(entries.items()):
        modules.update(part)
        if any(any(w) for w in part):
            marked.append(dict(row=a,column=b,constituents=[
                dict(weight=list(w),multiplicity=m,dimension=dimension(w)) for w,m in sorted(part.items())]))
    dim = sum(map(sum,table))
    assert dim==sum(m*dimension(w) for w,m in modules.items())
    method = (f'Hodge edges and {len(cases(J))} interior BGG calculations with exact rational '
              'ranks determine the table by symplectic Lefschetz reflection.'
              if n else 'The flag variety is a point. Its sole entry is the trivial representation.')
    entry = dict(id='c3-j'+'-'.join(J),lie_type='C3',m=None,block='Singular',
                 parabolic_subset=list(map(int,J)),dimension=dim,invariant_dimension=modules[ZERO],
                 g_action='Nontrivial' if marked else 'Trivial',status='Completed computation',
                 source='Parabolic Hodge cohomology, BGG ranks and Lefschetz reflection',
                 source_url='https://github.com/you-qi2121/small-quantum-group-center/blob/main/data/verification/c3-singular/README.md',
                 table=table,representations=[dict(highest_weight_latex=label(w),multiplicity=m,dimension=dimension(w))
                                              for w,m in sorted(modules.items())],
                 local_verification=method,
                 assumptions='Prime root order ℓ > 6 under the parabolic Springer comparison of Lachowska–Qi II. Node 3 is long.')
    if marked:
        entry['nontrivial_cells'] = marked
    return entry

def load():
    return json.loads(FILE.read_text(encoding='utf8'))

def compute():
    result = {}
    for j in SUBSETS:
        result[j] = calculate(j)
        x = record(j,result[j])
        print(j,x['dimension'],x['invariant_dimension'],x['representations'],flush=True)
    return result

def compare(entry,other):
    for k in ('id','dimension','invariant_dimension','g_action','table','nontrivial_cells'):
        assert entry.get(k)==other.get(k),(entry['id'],k)
    def normalized(x):
        return [(r['highest_weight_latex'].replace(' ',''),r['multiplicity'],r['dimension'])
                for r in x['representations']]
    assert normalized(entry)==normalized(other)

def verify():
    evidence = compute()
    assert evidence==load()
    data = json.loads((ROOT/'data/centers.json').read_text(encoding='utf8'))
    records = {r['id']:r for r in data['records'] if r['lie_type']=='C3'}
    assert len(records)==8
    for j,item in evidence.items():
        entry = record(j,item)
        if j=='12':
            compare(entry,records[entry['id']])
        else:
            assert entry==records[entry['id']]
    compare(record('',calculate('')) | {'id':'c3-principal'},records['c3-principal'])
    print('PASS C3 singular blocks and independent comparison to both published tables.')

if __name__=='__main__':
    if sys.argv[1:]==['--write']:
        evidence = compute()
        FILE.parent.mkdir(parents=True,exist_ok=True)
        FILE.write_text(json.dumps(evidence,indent=2)+'\n',encoding='utf8',newline='\n')
    else:
        assert not sys.argv[1:]
        verify()
