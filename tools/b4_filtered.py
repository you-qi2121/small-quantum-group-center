"""Filtered exact BGG elimination for B4. See data/verification/b4/higher-bgg.md.

The input matrices are consumed after the composition and digest checks. Each
coordinate of a lifted cycle is stored as a positive denominator and a sparse
numerator in the currently free parameters. All arithmetic is integral.
"""
from functools import lru_cache
from collections import defaultdict
from math import gcd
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
    # Apply a row to already lifted coordinates, with a common denominator.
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


def reduce_maps(inc,out,F,progress=None):
    """Return the diagonal incoming rank, full outgoing rank and reduced sizes.

    The incoming pivots give a lower bound. Its equality with the incoming
    rank from the independent negative-degree recurrence is mandatory.
    """
    f0,f1,f2=F
    assert len(inc)==len(f0) and len(out)==len(f1)
    assert all(f0[i]<=f1[j] for i,v in enumerate(inc) for j in v)
    assert all(f1[i]<=f2[j] for i,v in enumerate(out) for j in v)
    X={}
    left=right=free=0
    removed=0
    # Only the diagonal of the incoming matrix is needed. Preserve all
    # off-diagonal outgoing entries, including those in acyclic blocks.
    targets=defaultdict(dict)
    for i,col in enumerate(inc):
        inc[i]={k:x for k,x in col.items() if f1[k]==f0[i]}
    for k,col in enumerate(out):
        for j,x in col.items():
            targets[f2[j]].setdefault(j,{})[k]=x
        out[k]=None
    for d in sorted(set(f1)|set(f2)):
        I=[j for j,q in enumerate(f0) if q==d]
        J=[j for j,q in enumerate(f1) if q==d]
        K=[j for j,q in enumerate(f2) if q==d]
        js={j:k for k,j in enumerate(J)}
        ks={j:k for k,j in enumerate(K)}
        A=[{js[k]:v for k,v in inc[i].items() if k in js} for i in I]
        B=[{} for i in J]
        for j,row in targets[d].items():
            for i,x in row.items():
                if i in js:B[js[i]][ks[j]]=x
        for i in I:inc[i]=None
        piv=[[],[]]
        if J:
            u,v=paired(A,B,adaptive=True,pivots=piv)
            left+=u;right+=v
        del A,B
        # Set these incoming pivot coordinates to zero. Restricting the
        # outgoing equations to the complement preserves their rank.
        dropped={J[k] for _,k in piv[0]}
        cuts=[(K[j],J[k]) for j,k in piv[1]]
        sel={j for j,k in cuts}
        taken=dropped|{k for j,k in cuts}
        assert len(taken)==len(dropped)+len(cuts)
        for k in J:
            if k not in taken:
                X[k]=(1,{free:1})
                free+=1
        target=targets.pop(d,{})
        for j in K:
            target.setdefault(j,{})
        solve(cuts,target,X)
        # Check every pivot equation, then impose all residual equations.
        # Substitution keeps higher filtration corrections automatically.
        for k in sorted(K,key=lambda k:len(target[k])):
            _,row=substitution(target[k],X)
            if not row: continue
            assert k not in sel
            removed+=1
            eliminate(row,X)
        del target
        if progress is not None:
            progress(d,left,right,free,removed)
    assert left+right+free==len(out)
    assert 0 <= removed <= free
    active = {k for _,v in X.values() for k in v}
    assert len(active) == free-removed
    return [left,right+removed],(free,removed)


def filtration(spaces,dot,weight):
    # The first simple-root coefficient distinguishes the outer roots.
    outer=[r[0] for r in b4.roots()]
    def grade(d,term):
        sym,hor,vert=term
        p=sum(outer[k] for k in hor)
        s=sum(outer[k] for k in sym)
        assert sum(outer[k] for k in vert)==d+p+s
        return d,p,s
    return [[grade(-dot(v,weight)[0],t) for v,ts in space.items() for t in ts]
            for space in spaces]


def filtered_ranks(spaces,dot,weight,inc,out):
    F=filtration(spaces,dot,weight)
    ranks,sizes=reduce_maps(inc,out,F)
    print('B4 reduced source and effective rank',sizes,flush=True)
    return ranks
