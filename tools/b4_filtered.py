"""Filtered exact BGG elimination for B4. See data/verification/b4/higher-bgg.md.

The input matrices are consumed after the composition and digest checks. Each
coordinate of a lifted cycle is stored as a positive denominator and a sparse
numerator in the currently free parameters. All arithmetic is integral.
"""
from functools import lru_cache
from collections import defaultdict
from math import gcd
from itertools import groupby
from hashlib import sha256
from tempfile import TemporaryFile
from struct import Struct
from rank_four_bgg import paired
import verify_b4 as b4


def compile_action(act):
    def apply(op,term):
        return evaluate(factor(op)[1],{term:1},act).items()
    return apply


@lru_cache(maxsize=50000)
def factor(op):
    """Factor a homogeneous PBW polynomial without reordering its words."""
    if len(op)==1:
        word,c=op[0]
        return len(word),(None,tuple(reversed(word)),c)
    # A homogeneous sum of distinct PBW words has no empty word here.
    choices=[]
    for side in (0,1):
        pieces=defaultdict(list)
        for word,c in op:
            if side:
                pieces[word[-1]].append((word[:-1],c))
            else:
                pieces[word[0]].append((word[1:],c))
        nodes=[]
        cost=len(pieces)
        for r,terms in pieces.items():
            n,child=factor(tuple(terms))
            cost+=n
            nodes.append((r,child))
        choices.append((cost,(side,nodes,0)))
        if len(pieces)==1:break
    return min(choices,key=lambda x:x[0])


def evaluate(node,v,act):
    side,parts,c=node
    if side is None:
        for k in parts:
            if not v:return {}
            v=act(k,v)
        return v if c==1 else {t:c*a for t,a in v.items()}
    result={}
    for f,child in parts:
        if side:
            u=act(f,v)
            if not u:continue
            w=evaluate(child,u,act)
        else:
            u=evaluate(child,v,act)
            if not u:continue
            w=act(f,u)
        for k,x in w.items():
            result[k]=result.get(k,0)+x
    return {k:x for k,x in result.items() if x}


def addto(dst,src,c):
    if c:
        for k,x in src.items():
            v=dst.get(k,0)+c*x
            if v: dst[k]=v
            elif k in dst:del dst[k]


def substitution(row,X):
    """Evaluate known coordinates, ignoring those still to be solved."""
    nums={}
    den=1
    for i,c in row.items():
        if i not in X: continue
        d,v=X[i]
        if not v:continue
        a=d//gcd(den,d)
        if a!=1:
            den*=a
            nums={k:a*x for k,x in nums.items()}
        addto(nums,v,c*(den//d))
    return den,nums


def solve(cuts,outs,X):
    """Exact elimination and back substitution on the selected minor."""
    # 'cuts' lists (original equation number, pivot coordinate).
    # Only the pivot equations are needed to lift the free variables.
    pos={k:i for i,(_,k) in enumerate(cuts)}
    n=len(pos)
    buckets=[[] for _ in range(n)]
    rows=[]
    for l,(j,_) in enumerate(cuts):
        den,rhs=substitution(outs[j],X)
        row={k:x*den for k,x in outs[j].items() if k in pos}
        rows.append((row,rhs))
        for k in row:
            if pos[k]<l:buckets[pos[k]].append(l)
    for m,(_,i) in enumerate(cuts):
        w,b=rows[m]
        assert w[i] and all(pos[k]>=m for k in w)
        for l in buckets[m]:
            v,d=rows[l]
            if i not in v:continue
            h=gcd(v[i],w[i])
            a,z=w[i]//h,v[i]//h
            if a!=1:
                v={k:a*x for k,x in v.items()}
                d={k:a*x for k,x in d.items()}
            for k,c in w.items():
                x=v.get(k,0)-z*c
                if x:
                    if k not in v and pos[k]<l:buckets[pos[k]].append(l)
                    v[k]=x
                else:
                    v.pop(k,None)
            addto(d,b,-z)
            h=gcd(*v.values())
            if h>1:
                if d:h=gcd(h,*d.values())
                if h>1:
                    v={k:x//h for k,x in v.items()}
                    d={k:x//h for k,x in d.items()}
            rows[l]=v,d
        buckets[m]=None
    for m in reversed(range(n)):
        i=cuts[m][1]
        w,b=rows[m]
        coeff=w.pop(i)
        den,v=substitution(w,X)
        addto(v,b,den)
        den*=-coeff
        h=gcd(den,*v.values())
        if den<0:h=-h
        X[i]=den//h,{k:x//h for k,x in v.items()}


def eliminate(row,X):
    """Solve one independent constraint and update every lifted coordinate."""
    h=gcd(*row.values())
    if h>1:row={i:x//h for i,x in row.items()}
    # Newer coordinates usually have fewer occurrences.
    j=max(row)
    v=row.pop(j)
    for i,(d,b) in X.items():
        if j not in b:continue
        c=b.pop(j)
        g=gcd(c,v)
        z=v//g
        if z!=1:b={k:x*z for k,x in b.items()}
        addto(b,row,-c//g)
        d*=z
        h=gcd(d,*b.values())
        if d<0:h=-h
        if h!=1:b={k:x//h for k,x in b.items()}
        X[i]=d//h,b


def impose(equations,piv,X):
    """Solve the pivot equations and impose every remaining constraint."""
    sel={j for j,i in piv}
    solve(piv,equations,X)
    extra=set()
    for j,row in sorted(equations.items(),key=lambda e:len(e[1])):
        _,v=substitution(row,X)
        if not v:continue
        assert j not in sel
        extra.add(max(v))
        eliminate(v,X)
    return extra


def grade_plan(inc,targets,layers,d):
    """Find disjoint pivots on the diagonal of one fine grade."""
    I,J,K=[layer[d] for layer in layers]
    js={j:k for k,j in enumerate(J)}
    ks={j:k for k,j in enumerate(K)}
    A=[{js[k]:v for k,v in PAIR.iter_unpack(inc[i]) if k in js} for i in I]
    B=[{} for i in J]
    for row,col,value in TRIPLE.iter_unpack(targets.get(d,b'')):
        if col in js:B[js[col]][ks[row]]=value
    piv=[[],[]]
    if J:paired(A,B,adaptive=True,pivots=piv)
    P=[(I[j],J[k]) for j,k in piv[0]]
    Q=[(K[j],J[k]) for j,k in piv[1]]
    taken={k for j,k in P+Q}
    assert len(taken)==len(P)+len(Q)
    return P,Q,[k for k in J if k not in taken]


def incoming_pivots(grades,plan,layer,inc):
    """Certify extra incoming coordinates by independent rows modulo 2^31-1.

    Solve the selected equations of the transpose on the complement of Q.
    Keep the residual equations in echelon form on the free parameters.
    No modular rank is used as an upper bound.
    """
    free=[i for d in reversed(grades) for i in plan[d][2]]
    if not free:return set()
    # Each lane holds a sum of fewer than 2^32 products of 31-bit residues.
    # Mersenne reduction uses 2^31 = 1 in the field. The final subtraction
    # changes a lane equal to the modulus to its canonical value zero.
    shift=96
    prime=(1<<31)-1
    ones=((1<<(shift*len(free)))-1)//((1<<shift)-1)
    mask=ones*prime
    def reduce(v):
        x=(v&mask)+((v>>31)&mask)+((v>>62)&mask)+((v>>93)&(7*ones))
        x=(x&mask)+((x>>31)&mask)
        x=(x&mask)+((x>>31)&mask)
        return x-(((x+ones)>>31)&ones)*prime
    def linear(row):
        assert len(row)<1<<32
        return reduce(sum((c%prime)*Y.get(i,0) for i,c in row.items()))
    Y={i:1<<(shift*j) for j,i in enumerate(free)}
    basis={}
    for d in reversed(grades):
        P,Q,S=plan[d]
        pos={i:t for t,(j,i) in enumerate(P)}
        rows=[]
        # Triangularize the same minor as in paired elimination. Each
        # nonzero modular pivot also certifies a nonzero rational pivot.
        for t,(j,i) in enumerate(P):
            eq=dict(PAIR.iter_unpack(inc[j]))
            rhs=linear(eq)
            row={pos[k]:x%prime for k,x in eq.items() if k in pos and x%prime}
            while min(row)<t:
                key=min(row)
                s,b=rows[key]
                factor=prime-row[key]
                rhs=reduce(rhs+factor*b)
                for k,x in s.items():
                    y=(row.get(k,0)+factor*x)%prime
                    if y:row[k]=y
                    else:row.pop(k,None)
            assert min(row)==t
            inv=pow(row[t],-1,prime)
            rows.append(({k:(x*inv)%prime for k,x in row.items()},reduce(inv*rhs)))
        for t in reversed(range(len(P))):
            _,i=P[t]
            row,rhs=rows[t]
            del row[t]
            assert len(row)<1<<32
            v=reduce(rhs+sum(x*Y[P[k][1]] for k,x in row.items()))
            Y[i]=reduce((prime-1)*v)
        chosen={j for j,i in P}
        for j in layer[d]:
            if j in chosen:continue
            r=linear(dict(PAIR.iter_unpack(inc[j])))
            while r:
                k=(r.bit_length()-1)//shift
                c=r>>(shift*k)
                if k not in basis:
                    basis[k]=reduce(pow(c,-1,prime)*r)
                    break
                r=reduce(r+(prime-c)*basis[k])
    return {free[k] for k in basis}


def reduce_packed(inc,targets,F,nested=False,progress=None):
    """Choose incoming coordinates by grade, then lift outgoing solutions.

    The reverse sweep is restricted to one coarse grade. Its pivots
    must account for the full independently predicted incoming rank.
    The forward sweep retains the equations across all grades.
    """
    f0,f1,f2=F
    assert len(f0)==len(inc)
    layers=[defaultdict(list) for _ in F]
    for layer,grades in zip(layers,F):
        for j,q in enumerate(grades):layer[q].append(j)
    X={}
    left=right=free=removed=adjusted=0
    for tag,grp in groupby(sorted(set(f0)|set(f1)|set(f2)),lambda d:d[:3]):
        grades=list(grp)
        plan={d:grade_plan(inc,targets,layers,d) for d in grades}
        # Solve the transposed incoming systems inside this Levi block
        # in descending order, on the complement of the outgoing pivots.
        extra=incoming_pivots(grades,plan,layers[0],inc) if nested else set()
        for d in grades:
            left+=len(plan[d][0])
            for j in layers[0][d]:inc[j]=None
        left+=len(extra)
        adjusted+=len(extra)
        if progress:progress(tag,'reverse',left,adjusted)
        # All actual B equations remain, including off-diagonal blocks.
        for d in grades:
            P,Q,S=plan[d]
            for i in S:
                if i not in extra:
                    X[i]=1,{free:1}
                    free+=1
            right+=len(Q)
            equations={k:{} for k in layers[2][d]}
            for row,col,value in TRIPLE.iter_unpack(targets.pop(d,b'')):
                equations[row][col]=value
            removed+=len(impose(equations,Q,X))
            del equations
        if progress:progress(tag,'forward',left,right,free,removed)
    assert not targets and left+right+free==len(f1)
    assert len({k for _,v in X.values() for k in v})==free-removed
    return [left,right+removed],(free,removed,adjusted)


PAIR=Struct('<Iq')
TRIPLE=Struct('<IIq')


def packed_columns(engine,spaces,w,F):
    # The pair/triple constructors reject out-of-range entries without truncation.
    f0,f1,f2=F
    def encode(cols):
        h=sha256()
        for v in cols:
            h.update((repr(sorted(v.items()))+'\n').encode())
            yield b''.join(PAIR.pack(i,x) for i,x in v.items())
        hashes.append(h.hexdigest())
    hashes=[]
    inc=[bytearray() for _ in f0]
    with TemporaryFile() as tmp:
        sizes=[]
        for j,v in enumerate(encode(engine.columns(spaces[0],spaces[1],w))):
            tmp.write(v)
            sizes.append(len(v))
            for i,x in PAIR.iter_unpack(v):
                assert f1[i]>=f0[j]
                if f1[i][:3]==f0[j][:3]:inc[j].extend(PAIR.pack(i,x))
        assert len(sizes)==len(f0)
        out=list(encode(engine.columns(spaces[1],spaces[2],w)))
        assert len(out)==len(f1)
        tmp.seek(0)
        # Check BA exactly in the original basis. Values are Python integers.
        acc=[0]*len(f2)
        mark=[-1]*len(f2)
        for j,n in enumerate(sizes):
            col=tmp.read(n)
            assert len(col)==n
            touched=[]
            for i,x in PAIR.iter_unpack(col):
                for k,y in PAIR.iter_unpack(out[i]):
                    if mark[k]!=j:
                        mark[k]=j
                        touched.append(k)
                    acc[k]+=x*y
            assert all(acc[k]==0 for k in touched)
    buffers=defaultdict(bytearray)
    for i,col in enumerate(out):
        for k,x in PAIR.iter_unpack(col):
            tag=f2[k]
            assert f1[i]<=tag
            buffers[tag].extend(TRIPLE.pack(k,i,x))
        out[i]=None
    return inc,dict(buffers),hashes


def filtration(spaces,dot,weight,nested):
    """Refine the first cominuscule filtration inside the B3 root subsystem."""
    roots=[b4.simple(x) for x in b4.roots()]
    outer=[r[0] for r in roots]
    inner=[r[1] if not r[0] else 0 for r in roots]
    def grade(wt,term):
        sym,hor,vert=term
        p=sum(outer[k] for k in hor)
        s=sum(outer[k] for k in sym)
        assert sum(outer[k] for k in vert)==-wt[0]+p+s
        base=(-wt[0],p,s)
        if not nested:
            return base
        return base+(-wt[1],sum(inner[k] for k in hor),sum(inner[k] for k in sym))
    return [[grade(dot(v,weight),t) for v,ts in space.items() for t in ts]
            for space in spaces]


def certify(engine,module,row,col,weight,ch,nested=False):
    degree=row-col
    spaces=[engine.blocks(row,col,weight,i,ch) for i in range(degree-1,degree+2)]
    F=filtration(spaces,engine.dot,weight,nested)
    dims=list(map(len,F))
    assert dims==b4.chain_dimensions(ch,row,col,weight)
    inc,buffers,hashes=packed_columns(engine,spaces,weight,F)
    module.root_action.cache_clear()
    del spaces
    ranks,(free,removed,adjusted)=reduce_packed(inc,buffers,F,nested=nested)
    # Check the incoming pivots against negative-degree vanishing.
    chain=[0]*degree
    for x,m in ch.items():
        mu,i=b4.dominant(x)
        if mu==weight and i<degree:
            chain[i]+=m
    incoming=0
    for n in chain:
        incoming=n-incoming
        assert incoming>=0
    assert ranks[0]==incoming
    mult=dims[1]-sum(ranks)
    assert mult==free-removed>=0
    print('B4 reduced source, effective rank, extra incoming pivots',free,removed,adjusted,flush=True)
    return dict(weight=list(weight),dimension=b4.dimension(weight),chain_dimensions=dims,
                ranks=ranks,multiplicity=mult,matrix_sha256=hashes)
