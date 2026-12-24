"""B4 degree-zero/one BGG rank certificates in an explicit so(9) matrix model.

The coefficient-module quotient is the Hemelsoet--Voorhaar presentation.
See data/verification/b4/differential-certification.md for conventions and proof.
All matrix entries and composition checks are integral; ranks are computed
modulo 1000003 and combined with geometric lower bounds over characteristic zero.
"""
from collections import Counter, defaultdict
from functools import cache, lru_cache
from itertools import combinations, combinations_with_replacement
from math import comb
from pathlib import Path
import hashlib,json,sys
import verify_b4 as b4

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
ROOTS=b4.roots()
POSITIVES=[]
for root in ROOTS:
    support=[i for i,x in enumerate(root) if x]
    if len(support)==1:
        i=support[0];mat={(i,8):1,(8,i+4):-1}
    else:
        i,j=support
        mat=({(i,j):1,(j+4,i+4):-1} if root[j]==-1 else {(i,j+4):1,(j,i+4):-1})
    POSITIVES.append(mat)
NEGATIVES=[{(j,i):v for (i,j),v in mat.items()} for mat in POSITIVES]
MATRICES=POSITIVES+NEGATIVES+[{(i,i):1,(i+4,i+4):-1} for i in range(4)]
WEIGHTS=ROOTS+tuple(b4.negative(r) for r in ROOTS)+(b4.ZERO,)*4
ROOT_INDEX={w:i for i,w in enumerate(WEIGHTS[:32])}
SIMPLES=[ROOT_INDEX[b4.negative(b4.euclidean(tuple(int(i==k) for k in range(4))))] for i in range(4)]

@cache
def lie(a,b):
    matrix=bracket(MATRICES[a],MATRICES[b])
    if not matrix:return ()
    wt=b4.add(WEIGHTS[a],WEIGHTS[b])
    if any(wt):
        target=ROOT_INDEX[wt];base=MATRICES[target];pivot=next(iter(base))
        assert matrix.get(pivot,0)%base[pivot]==0
        coeff=matrix[pivot]//base[pivot]
        assert matrix=={k:v*coeff for k,v in base.items()}
        return ((target,coeff),)
    coeffs=tuple((32+i,matrix[i,i]) for i in range(4) if matrix.get((i,i)))
    rebuilt=Counter()
    for index,c in coeffs:
        for k,v in MATRICES[index].items():rebuilt[k]+=c*v
    assert matrix=={k:v for k,v in rebuilt.items() if v}
    return coeffs

@cache
def phi(b):
    return tuple((target-16,n-16,c) for n in range(16,32) for target,c in lie(b,n))

@cache
def sym_action(f,u):
    return tuple((n-16,-c) for n in range(16,32) for target,c in lie(f,n) if target==16+u)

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
            action=sym_action(f,value) if segment==0 else lie(f,value if segment==1 else value+16)
            for target,c in action:
                if segment==1 and target>=16:
                    for n,u,scalar in phi(target):
                        vertical,npos=insert(term[2],n,True)
                        if vertical is None:continue
                        symmetric,_=insert(term[0],u,False)
                        sign=1 if (len(remaining)-pos+len(term[2])-npos)%2==0 else -1
                        result[symmetric,remaining,vertical]-=c*scalar*sign
                else:
                    if segment==2:target-=16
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
    for indices in choose(range(16),degree):
        wt=tuple(sum(ROOTS[i][k] for i in indices) for k in range(4))
        result[wt].append(indices)
    return result

def basis(row,col,weight):
    wt=b4.euclidean(weight);out=[]
    for h in range(col+1):
        for sw,ss in grouped(col-h,True).items():
            for hw,hs in grouped(h).items():
                vw=tuple(s+x-y for s,x,y in zip(sw,hw,wt))
                vs=grouped(row+col-h).get(vw,())
                out.extend((s,hor,v) for s in ss for hor in hs for v in vs)
    return out

def columns(col,weight,row=None):
    row=col if row is None else row
    source=basis(row,col,weight)
    assert len(source)==b4.character(row,col)[b4.euclidean(weight)]
    labels=[sum(a*b for a,b in zip(row,weight)) for row in b4.CARTAN]
    for term in source:
        image={}
        for k,f in enumerate(SIMPLES):
            current={term:1}
            for _ in range(labels[k]+1):current=apply(f,current)
            for target,c in current.items():image[k,target]=c
        yield image

def power(f,n,vector):
    for _ in range(n):vector=apply(f,vector)
    return vector

def degree_one_columns(row,col,weight,check_composition=False):
    ns=[1+sum(a*b for a,b in zip(r,weight)) for r in b4.CARTAN]
    targets=[]
    for i in range(4):
        for j in range(4):
            if i==j or (not b4.CARTAN[j][i] and i>j):continue
            targets.append((i,j))
    def image(source,term):
        out=Counter()
        for i,j in targets:
            ni,nj=ns[i],ns[j];M=nj-b4.CARTAN[j][i]*ni
            if source==i:
                for t,c in power(SIMPLES[j],M,{term:1}).items():out[(i,j),t]+=c
            elif source==j:
                # Q f_j^nj = f_j^M f_i^ni. Serre truncates the adjoint expansion.
                for k in range(-b4.CARTAN[j][i]*ni+1):
                    for t in range(k+1):
                        coeff=(-1 if t%2 else 1)*comb(M,k)*comb(k,t)
                        v=power(SIMPLES[j],t+M-k-nj,{term:1})
                        v=power(SIMPLES[i],ni,v)
                        v=power(SIMPLES[j],k-t,v)
                        for dest,c in v.items():out[(i,j),dest]-=coeff*c
        return {k:v for k,v in out.items() if v}
    if check_composition:
        for source_image in columns(col,weight,row):
            result=Counter()
            for (source,term),c in source_image.items():
                for target,v in image(source,term).items():result[target]+=c*v
            assert not any(result.values()),(row,col,weight)
    for i in range(4):
        wt=list(weight);wt[i]-=ns[i]
        for term in basis(row,col,tuple(wt)):yield image(i,term)

def modular_rank(cols,prime=1000003,sparse_order=False):
    if sparse_order:
        images=list(cols)
        frequency=Counter(key for image in images for key in image)
        ordered=sorted(frequency,key=lambda key:(frequency[key],key))
        indices={key:i for i,key in enumerate(ordered)}
        digest=hashlib.sha256()
        for image in images:digest.update((repr(sorted(image.items()))+'\n').encode())
        nonzero=sum(map(len,images))
        vectors=[{indices[k]:c%prime for k,c in image.items() if c%prime} for image in images]
        del images
        pivots={}
        for v in sorted(vectors,key=len):
            while v:
                pivot=min(v)
                if pivot not in pivots:
                    inv=pow(v[pivot],-1,prime)
                    pivots[pivot]={k:c*inv%prime for k,c in v.items()};break
                factor=v[pivot]
                for k,c in pivots[pivot].items():
                    value=(v.get(k,0)-factor*c)%prime
                    if value:v[k]=value
                    else:v.pop(k,None)
        return {'source_dimension':len(vectors),'rank_mod_prime':len(pivots),'prime':prime,
                'nonzero_entries':nonzero,'matrix_sha256':digest.hexdigest(),'kernel_upper_bound':len(vectors)-len(pivots)}
    pivots={};digest=hashlib.sha256();ncols=0;nonzero=0
    for image in cols:
        ncols+=1;nonzero+=len(image)
        digest.update((repr(sorted(image.items()))+'\n').encode())
        v={k:c%prime for k,c in image.items() if c%prime}
        while v:
            pivot=min(v)
            if pivot not in pivots:
                inv=pow(v[pivot],-1,prime)
                pivots[pivot]={k:c*inv%prime for k,c in v.items()};break
            factor=v[pivot]
            for k,c in pivots[pivot].items():
                value=(v.get(k,0)-factor*c)%prime
                if value:v[k]=value
                else:v.pop(k,None)
    return {'source_dimension':ncols,'rank_mod_prime':len(pivots),'prime':prime,
            'nonzero_entries':nonzero,'matrix_sha256':digest.hexdigest(),'kernel_upper_bound':ncols-len(pivots)}

def verify_relations():
    # Every matrix commutator decomposes exactly in the claimed Lie basis.
    for a in range(36):
        for b in range(36):lie(a,b)
    for b in range(16,36):
        for n,u,c in phi(b):
            assert b4.add(ROOTS[u],b4.negative(ROOTS[n]))==WEIGHTS[b]
    for f in range(16,32):
        for u in range(16):
            for target,c in sym_action(f,u):
                assert ROOTS[target]==b4.add(WEIGHTS[f],ROOTS[u])
    terms=basis(1,1,b4.ZERO)+basis(1,1,b4.VECTOR)
    for term in terms:
        for f in SIMPLES:
            for g in SIMPLES:
                actual=Counter(apply(f,apply(g,{term:1})))
                for t,c in apply(g,apply(f,{term:1})).items():actual[t]-=c
                for h,c in lie(f,g):
                    for t,v in apply(h,{term:1}).items():actual[t]-=c*v
                assert not any(actual.values()),(f,g,term)
    print('Lie relations PASS',flush=True)

RECEIPT=Path(__file__).resolve().parents[1]/'data/verification/b4/differential-certificate.json'

def compute():
    assert all(1000003 % divisor for divisor in range(2,1001))
    verify_relations()
    degree_zero=[]
    degree_one=[]
    exact=[]
    for col in (1,2,3):
        ch=b4.character(col,col)
        candidates=sorted({b4.dominant(w)[0] for w in ch if b4.dominant(w)[1]==0})
        for weight in candidates:
            record=modular_rank(columns(col,weight))
            record.update(column=col,weight=list(weight))
            assert record['kernel_upper_bound']==(1 if weight==b4.ZERO else 0)
            degree_zero.append(record)
            root_action.cache_clear()
        exact.append({'row':col,'column':col,'dimension':1,'constituents':[{'weight':[0,0,0,0],'multiplicity':1,'dimension':1}]})
        print(f'PASS B4 H0: ({col},{col}) and reflection, dimension 1',flush=True)
    for col in (1,2):
        row=col+1
        ch=b4.character(row,col)
        candidates=sorted({b4.dominant(w)[0] for w in ch if b4.dominant(w)[1]==1})
        for weight in candidates:
            incoming=modular_rank(columns(col,weight,row))
            outgoing=modular_rank(degree_one_columns(row,col,weight,True),sparse_order=True)
            upper=outgoing['source_dimension']-incoming['rank_mod_prime']-outgoing['rank_mod_prime']
            assert upper==(4 if weight==b4.ZERO else 0)
            degree_one.append({'row':row,'column':col,'weight':list(weight),'incoming':incoming,'outgoing':outgoing,'upper':upper})
            root_action.cache_clear()
        exact.append({'row':row,'column':col,'dimension':4,'constituents':[{'weight':[0,0,0,0],'multiplicity':4,'dimension':1}]})
        print(f'PASS B4 H1: ({row},{col}) and reflection, dimension 4',flush=True)
    return {'method':'Explicit integral so(9) quotient action, degree-zero and degree-one BGG maps; modular rank lower bounds; geometric multiplicity lower bounds; integral d1*d0 checks.',
            'prime':1000003,'degree_zero':degree_zero,'degree_one':degree_one,'exact_cells':exact}

def verify():
    result=compute()
    assert result==json.loads(RECEIPT.read_text(encoding='utf-8'))
    print('PASS B4: all differential matrices regenerated and ranks replayed; 10 new exact cells including reflections.')
    return result

if __name__=='__main__':
    if sys.argv[1:]==['--write']:
        RECEIPT.write_text(json.dumps(compute(),indent=2)+'\n',encoding='utf-8',newline='\n')
    else:
        assert not sys.argv[1:], 'Usage: python tools/b4_differentials.py [--write]'
        verify()
