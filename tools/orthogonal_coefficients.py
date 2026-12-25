"""Integral orthogonal and symplectic Lie algebra action on parabolic polyvector coefficients."""
from collections import Counter, defaultdict
from functools import cache, lru_cache
from itertools import combinations, combinations_with_replacement
from types import SimpleNamespace

def mul(a,b):
    out=Counter()
    for (i,j),v in a.items():
        for (k,l),w in b.items():
            if j==k:out[i,l]+=v*w
    return {k:v for k,v in out.items() if v}
def bracket(a,b):
    out=Counter(mul(a,b))
    for k,v in mul(b,a).items():out[k]-=v
    return {k:v for k,v in out.items() if v}
def coefficients(datum, ROOTS, MATRICES, WEIGHTS):
    # The first N roots complement the parabolic, the next N span its
    # nilradical. Levi root spaces follow. The Cartan basis comes last.
    N = len(ROOTS)
    rank = len(datum.RHO2)
    cartan_start = len(WEIGHTS)-rank
    ROOT_INDEX = {w:i for i,w in enumerate(WEIGHTS[:cartan_start])}
    SIMPLES = [ROOT_INDEX[datum.negative(datum.euclidean(tuple(int(i==k) for k in range(rank))))] for i in range(rank)]
    @cache
    def lie(a,b):
        matrix=bracket(MATRICES[a],MATRICES[b])
        if not matrix:return ()
        wt=datum.add(WEIGHTS[a],WEIGHTS[b])
        if any(wt):
            target=ROOT_INDEX[wt];base=MATRICES[target];pivot=next(iter(base))
            assert matrix.get(pivot,0)%base[pivot]==0
            coeff=matrix[pivot]//base[pivot]
            assert matrix=={k:v*coeff for k,v in base.items()}
            return ((target,coeff),)
        coeffs=tuple((cartan_start+i,matrix[i,i]) for i in range(rank) if matrix.get((i,i)))
        rebuilt=Counter()
        for index,c in coeffs:
            for k,v in MATRICES[index].items():rebuilt[k]+=c*v
        assert matrix=={k:v for k,v in rebuilt.items() if v}
        return coeffs

    @cache
    def phi(b):
        return tuple((target-N,n-N,c) for n in range(N,2*N) for target,c in lie(b,n))

    @cache
    def sym_action(f,u):
        return tuple((n-N,-c) for n in range(N,2*N) for target,c in lie(f,n) if target==N+u)

    def insert(values,value,exterior):
        if exterior and value in values:return None,0
        pos=sum(v<value for v in values)
        return values[:pos]+(value,)+values[pos:],pos

    @lru_cache(maxsize=100000)
    def root_action(f,term):
        result=Counter()
        for segment,values in enumerate(term):
            for pos,value in enumerate(values):
                remaining=values[:pos]+values[pos+1:]
                action=sym_action(f,value) if segment==0 else lie(f,value if segment==1 else value+N)
                for target,c in action:
                    if segment==1 and target>=N:
                        for n,u,scalar in phi(target):
                            vertical,npos=insert(term[2],n,True)
                            if vertical is None:continue
                            symmetric,_=insert(term[0],u,False)
                            sign=1 if (len(remaining)-pos+len(term[2])-npos)%2==0 else -1
                            result[symmetric,remaining,vertical]-=c*scalar*sign
                    else:
                        if segment==2:target-=N
                        updated,newpos=insert(remaining,target,segment!=0)
                        if updated is not None:
                            sign=(1 if (newpos-pos)%2==0 else -1) if segment else 1
                            result[term[:segment]+(updated,)+term[segment+1:]]+=c*sign
        return {k:v for k,v in result.items() if v}

    def apply(f,vector):
        out=Counter()
        for term,c in vector.items():
            for target,v in root_action(f,term).items():out[target]+=c*v
        return {k:v for k,v in out.items() if v}

    @cache
    def grouped(degree,symmetric=False):
        result=defaultdict(list)
        choose=combinations_with_replacement if symmetric else combinations
        for indices in choose(range(N),degree):
            wt=tuple(sum(ROOTS[i][k] for i in indices) for k in range(rank))
            result[wt].append(indices)
        return result

    def basis(row,col,weight):
        wt=datum.euclidean(weight);out=[]
        for h in range(col+1):
            H = grouped(h)
            V = grouped(row+col-h)
            for sw,ss in grouped(col-h,True).items():
                if len(H)<=len(V):
                    for hw,hs in H.items():
                        vs=V.get(tuple(s+x-y for s,x,y in zip(sw,hw,wt)))
                        if vs:
                            out.extend((s,hor,v) for s in ss for hor in hs for v in vs)
                else:
                    # Keep the same basis order as in the horizontal iteration.
                    matches = {}
                    for vw,vs in V.items():
                        hw = tuple(v+y-s for s,v,y in zip(sw,vw,wt))
                        if hw in H:
                            matches[hw] = vs
                    for hw,hs in H.items():
                        if hw in matches:
                            out.extend((s,hor,v) for s in ss for hor in hs for v in matches[hw])
        return out

    return SimpleNamespace(lie=lie, phi=phi, sym_action=sym_action, apply=apply,
                           SIMPLES=SIMPLES, root_action=root_action, basis=basis)
