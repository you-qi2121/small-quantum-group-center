"""Integral BGG operators for B4 and exact cohomology by rational elimination."""
from collections import Counter, defaultdict
from functools import cache, lru_cache
from math import gcd
from itertools import islice
import hashlib
import json
import sys
import verify_b4 as b
import b4_differentials as d

# Index elements by w(2 rho). Record a reduced word in application order.
def reflect(i, x):
    y = list(x)
    if i == 3:
        y[i] *= -1
    else:
        y[i], y[i+1] = y[i+1], y[i]
    return tuple(y)

def transform(word, x):
    for i in word:
        x = reflect(i, x)
    return x

words = {b.RHO2: ()}
levels = [[b.RHO2]]
for length in range(1, 17):
    layer = []
    for x in levels[-1]:
        for i in range(4):
            y = reflect(i, x)
            if y not in words:
                words[y] = words[x] + (i,)
                layer.append(y)
    levels.append(layer)
assert {b.act(w, b.RHO2): l for w,l in b.signed_weyl()} == {w:len(v) for w,v in words.items()}

parents = {}
signs = {}
for v,word in words.items():
    # Subword criterion. Each diamond imposes one relation between edge signs.
    subs = [transform(word[:i]+word[i+1:], b.RHO2) for i in range(len(word))]
    parents[v] = sorted({u for u in subs if len(words[u]) == len(word)-1})
    diamonds = defaultdict(list)
    for u in parents[v]:
        for x in parents[u]:
            diamonds[x].append(u)
    if word:
        signs[parents[v][0],v] = 1
    for _ in parents[v]:
        for x,(u,t) in diamonds.items():
            if (t,v) in signs:
                u,t = t,u
            if (u,v) in signs:
                value = -signs[u,v]*signs[x,u]*signs[x,t]
                assert signs.setdefault((t,v), value) == value
    assert all((u,v) in signs for u in parents[v])

@cache
def dot(v, weight):
    shifted = tuple(2*a+r for a,r in zip(b.euclidean(weight), b.RHO2))
    return b.simple(tuple((a-r)//2 for a,r in zip(transform(words[v], shifted), b.RHO2)))

@lru_cache(maxsize=60000)
def ordered(last, word):
    """PBW order, with the divisor on the right. XY = YX + [X,Y]."""
    for k,(x,y) in enumerate(zip(word,word[1:])):
        if x == y or y == last or (x != last and x < y):
            continue
        out = Counter()
        for pair,c in [((y,x),1)] + [((z,),m) for z,m in d.lie(x,y)]:
            for w,n in ordered(last, word[:k]+pair+word[k+2:]):
                out[w] += c*n
        return tuple((w,n) for w,n in out.items() if n)
    return ((word,1),)

@cache
def division_path(u,v,weight):
    """Minimize intermediate PBW heights among valid left descents."""
    def height(a,z):
        return sum(dot(a,weight)) - sum(dot(z,weight))
    choices = []
    for i in range(4):
        t = reflect(i,v)
        if len(words[t]) >= len(words[v]):
            continue
        if t == u:
            return height(u,v),0,i
        x = reflect(i,u)
        assert x in parents[t]
        peak,work,_ = division_path(x,t,weight)
        choices.append((max(peak,height(u,v)),work+height(x,t),i))
    return min(choices)

@cache
def operator(u,v,weight):
    """Monic Verma inclusion on a Bruhat cover by exact PBW right division."""
    assert u in parents[v]
    _,_,i = division_path(u,v,weight)
    f = d.SIMPLES[i]
    t = reflect(i,v)
    n = dot(t,weight)[i] - dot(v,weight)[i]
    assert n > 0
    if t == u:
        return (((f,)*n,1),)
    x = reflect(i,u)
    m = dot(x,weight)[i] - dot(u,weight)[i]
    assert x in parents[t] and m > 0
    # Normalize the preceding operator first. Multiplication one generator
    # at a time combines equal PBW words before further commutators expand.
    numerator = Counter()
    for word,c in operator(x,t,weight):
        for monomial,a in ordered(f, word):
            numerator[monomial] += a*c
    for _ in range(n):
        product = Counter()
        for word,c in numerator.items():
            if c:
                for monomial,a in ordered(f, (f,) + word):
                    product[monomial] += a*c
        numerator = product
    out = []
    for word,c in numerator.items():
        if c:
            assert word[-m:] == (f,)*m
            out.append((word[:-m],c))
    difference = tuple(a-z for a,z in zip(dot(u,weight),dot(v,weight)))
    assert [(len(w),c) for w,c in out if len(w)>=sum(difference)] == [(sum(difference),1)]
    return tuple(out)

def blocks(row,col,weight,degree,ch):
    spaces = {}
    for v in levels[degree]:
        wt = dot(v,weight)
        size = ch[b.euclidean(wt)]
        if size:
            basis = d.basis(row,col,wt)
            assert len(basis) == size
            spaces[v] = basis
    return spaces

def matrix(source,target,weight):
    indices = {(v,t):k for k,(v,t) in enumerate((v,t) for v in target for t in target[v])}
    columns = []
    for u,terms in source.items():
        edges = [(v,signs[u,v],operator(u,v,weight)) for v in target if u in parents[v]]
        for t in terms:
            image = Counter()
            for v,sign,op in edges:
                for word,c in op:
                    vector = {t:c*sign}
                    for f in reversed(word):
                        vector = d.apply(f,vector)
                        if not vector:
                            break
                    for s,a in vector.items():
                        image[indices[v,s]] += a
            columns.append({k:c for k,c in image.items() if c})
    return columns

def rank(columns):
    """Eliminate sparse columns over Q, cancelling content after each pivot."""
    cols = [dict(c) for c in columns]
    rows = defaultdict(set)
    buckets = defaultdict(set)
    for j,c in enumerate(cols):
        if c:
            buckets[len(c)].add(j)
            for i in c:
                rows[i].add(j)
    result = 0
    while buckets:
        size = min(buckets)
        if not buckets[size]:
            del buckets[size]
            continue
        j = buckets[size].pop()
        w = cols[j]
        i = min(w,key=lambda k:(len(rows[k]),abs(w[k]),k))
        for k in w:
            rows[k].remove(j)
        for l in tuple(rows[i]):
            v = cols[l]
            buckets[len(v)].remove(l)
            g = gcd(v[i],w[i])
            a, z = w[i]//g, v[i]//g
            if a != 1:
                v = {k:a*c for k,c in v.items()}
            for k,c in w.items():
                old = v.get(k,0)
                new = old-z*c
                if new:
                    v[k] = new
                    if not old:
                        rows[k].add(l)
                else:
                    del v[k]
                    rows[k].remove(l)
            if v:
                content = gcd(*v.values())
                if content > 1:
                    v = {k:c//content for k,c in v.items()}
                buckets[len(v)].add(l)
            cols[l] = v
        cols[j] = None
        result += 1
    return result

def paired(incoming, outgoing, sample=1, adaptive=False):
    """Exact ranks of consecutive maps, assuming outgoing * incoming = 0.

    The columns of the incoming map and rows of the outgoing map are
    orthogonal families on the middle coordinates. A pivot on one side
    permits deletion of its coordinate on the other side without loss
    of rank. See data/verification/b4/higher-bgg.md.
    """
    left=[dict(col) for col in incoming]
    right=[{} for _ in range(1+max((max(v,default=-1) for v in outgoing),default=-1))]
    for k,vec in enumerate(outgoing):
        for i,c in vec.items():
            right[i][k]=c
    size=len(outgoing)
    vectors=[left,right]
    support=[[set() for _ in range(size)] for _ in range(2)]
    buckets=defaultdict(set)
    for side,vs in enumerate(vectors):
        for j,v in enumerate(vs):
            if v:
                buckets[len(v)].add((side,j))
                for k in v:support[side][k].add(j)
    # In adaptive mode also index middle coordinates by incidence count.
    small = defaultdict(set)
    if adaptive:
        for side,rows in enumerate(support):
            for i,row in enumerate(rows):
                if row:
                    small[len(row)].add((side,i))

    def choices(n):
        while not small[min(small)]:
            del small[min(small)]
        h = min(small)
        # Estimate the number of products introduced by the pivot. Prefer
        # ties that erase more incidences from the orthogonal family.
        for side,i in islice(small[h],8):
            vs = vectors[side]
            j = min(support[side][i],key=lambda j:len(vs[j]))
            yield ((len(vs[j])-1)*(h-1),-len(support[1-side][i]),side,j,i)
        for side,j in islice(buckets[n],8):
            rs = support[side]
            i = min(vectors[side][j],key=lambda i:len(rs[i]))
            yield ((n-1)*(len(rs[i])-1),-len(support[1-side][i]),side,j,i)

    ranks=[0,0]
    while buckets:
        n=min(buckets)
        if not buckets[n]:
            del buckets[n]
            continue
        # Sample short vectors to reduce fill on the larger complexes.
        def score(pair):
            side,j = pair
            w = vectors[side][j]
            rows,opp = support[side],support[1-side]
            i = min(w,key=lambda k:(len(rows[k]),-len(opp[k]),abs(w[k]),k))
            return ((len(rows[i])-1)*(n-1)-len(opp[i]),side,j,i)
        if adaptive:
            _,_,side,j,i = min(choices(n))
            buckets[len(vectors[side][j])].remove((side,j))
        elif sample == 1:
            _,side,j,i = score(buckets[n].pop())
        else:
            _,side,j,i = min(map(score,islice(buckets[n],sample)))
            buckets[n].remove((side,j))
        cols,rows=vectors[side],support[side]
        w=cols[j]
        opp=support[1-side]
        if adaptive:
            for k in w:
                small[len(rows[k])].remove((side,k))
            if opp[i]:
                small[len(opp[i])].remove((1-side,i))
        for k in w:rows[k].remove(j)
        for l in tuple(rows[i]):
            v=cols[l]
            buckets[len(v)].remove((side,l))
            g=gcd(v[i],w[i])
            a,z=w[i]//g,v[i]//g
            if a!=1:v={k:a*c for k,c in v.items()}
            for k,c in w.items():
                old=v.get(k,0)
                new=old-z*c
                if new:
                    v[k]=new
                    if not old:rows[k].add(l)
                else:
                    del v[k]
                    rows[k].remove(l)
            if v:
                content=gcd(*v.values())
                if content>1:v={k:c//content for k,c in v.items()}
                buckets[len(v)].add((side,l))
            cols[l]=v
        # Restriction is injective on the opposite span by orthogonality.
        for l in opp[i]:
            v=vectors[1-side][l]
            buckets[len(v)].remove((1-side,l))
            del v[i]
            assert v
            buckets[len(v)].add((1-side,l))
        if adaptive:
            for k in w:
                if rows[k]:
                    small[len(rows[k])].add((side,k))
        opp[i].clear()
        cols[j]=None
        ranks[side]+=1
    return ranks

def certify(row,col,weight,ch):
    degree = row-col
    spaces = [blocks(row,col,weight,i,ch) for i in range(degree-1,degree+2)]
    dims = [sum(map(len,s.values())) for s in spaces]
    assert dims == b.chain_dimensions(ch,row,col,weight)
    incoming,outgoing = [matrix(a,z,weight) for a,z in zip(spaces,spaces[1:])]
    for vector in incoming:
        composition = Counter()
        for k,c in vector.items():
            for j,a in outgoing[k].items():
                composition[j] += c*a
        assert not any(composition.values())
    d.root_action.cache_clear()
    if ((weight == b.ZERO and (row,col) in {(6,2),(7,2),(8,2),(9,2),(12,3)})
            or (weight == b.VECTOR and (row,col)==(10,3))):
        ranks = paired(incoming, outgoing, adaptive=True)
    elif col == 2 and row in (4,5) and weight == b.ZERO:
        ranks = paired(incoming, outgoing, sample=12 if row == 5 else 1)
    else:
        ranks = list(map(rank,(incoming,outgoing)))
    multiplicity = dims[1]-sum(ranks)
    assert multiplicity >= 0
    def digest(cols):
        h = hashlib.sha256()
        for v in cols:
            h.update((repr(sorted(v.items()))+'\n').encode())
        return h.hexdigest()
    return dict(weight=list(weight),dimension=b.dimension(weight),chain_dimensions=dims,
                ranks=ranks,multiplicity=multiplicity,matrix_sha256=list(map(digest,(incoming,outgoing))))

def cell(row,col,partial=False):
    ch = b.character(row,col)
    weights = sorted({b.dominant(w)[0] for w in ch if b.dominant(w)[1]==row-col})
    if partial:
        weights.remove(b.ZERO)
    records = [certify(row,col,w,ch) for w in weights]
    dim = sum(r['multiplicity']*r['dimension'] for r in records)
    print('B4',row,col,dim,[(r['weight'],r['ranks'],r['multiplicity']) for r in records],flush=True)
    return dict(row=row,column=col,dimension=None if partial else dim,weights=records)


FILE = b.RECEIPT.with_name('higher-bgg.json')

def targets():
    # (2,1) is an independent overlap with the low-degree verifier.
    return ([(r,1,False) for r in range(2,16)] +
            [(r,2,False) for r in range(4,15)] +
            [(r,3,r < 12) for r in range(10,14)])

def verify():
    saved = json.loads(FILE.read_text(encoding='utf-8'))
    assert len(saved) == len(targets())
    import os
    if os.environ.get('GITHUB_ACTIONS') == 'true' and sys.platform == 'linux':
        # Distribute the largest independent cells across the Linux runner.
        from concurrent.futures import ProcessPoolExecutor
        order = {(7,2):0, (6,2):1, (8,2):2, (12,3):3, (9,2):4, (5,2):5, (10,2):6}
        jobs = sorted(zip(saved,targets()),key=lambda item:order.get(item[1][:2],3))
        with ProcessPoolExecutor(max_workers=4) as pool:
            pending = [(pool.submit(cell,*params),entry) for entry,params in jobs]
            for task,entry in pending:
                assert task.result() == entry
    else:
        for entry,params in zip(saved,targets()):
            assert cell(*params) == entry
    print('PASS B4 higher BGG matrices, integral compositions and rational ranks.')

if __name__ == '__main__':
    if sys.argv[1:] == ['--write']:
        cells = [cell(*params) for params in targets()]
        FILE.write_text(json.dumps(cells,indent=2)+'\n',encoding='utf-8',newline='\n')
    else:
        assert not sys.argv[1:]
        verify()
