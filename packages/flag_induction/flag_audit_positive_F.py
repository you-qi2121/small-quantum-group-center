"""Independent positive-root chart model for F_{r,s} on SL_n/B.

New audit code; no existing normal-form module is imported.  A basis vector
is (A,B,G): sorted exterior alpha indices, sorted exterior beta indices,
and a sorted symmetric gamma word.  All alphas precede all betas.  The
BGG operators come from the independently audited negative-Verma caches;
negative transpose sends each PBW matrix unit E_ba to -E_ab.

Example:
  python flag_audit_positive_F.py --n 4 --case 3,3 --case 3,4 \
    --cache audit_bgg_block_validation/A3_2theta_block.jsonl \
    --output flag_audit_n4_positive_F.json
"""

import argparse
from collections import defaultdict
from fractions import Fraction
from functools import lru_cache
from itertools import combinations, combinations_with_replacement
import hashlib
import json
from math import comb
from pathlib import Path
import time

import sympy as sp

from typeA_bgg_maps import TypeABGGMaps
from typeA_bgg_certificate import load_maps, deterministic_signs


def clean(v):
    return {w:c for w,c in v.items() if c}


def exterior(word):
    if len(set(word)) != len(word):
        return (), 0
    inv=sum(word[i]>word[j] for i in range(len(word))
            for j in range(i+1,len(word)))
    return tuple(sorted(word)), (-1 if inv%2 else 1)


def inverse(p):
    q=[0]*len(p)
    for i,j in enumerate(p):q[j]=i
    return tuple(q)


class PositiveF:
    def __init__(self,n,r,s,hessian=True):
        self.n,self.r,self.s=n,r,s
        self.roots=tuple((u,v) for u in range(n) for v in range(u+1,n))
        self.idx={root:i for i,root in enumerate(self.roots)}
        self.N=len(self.roots)
        self.hessian=hessian
        self.root_weights=tuple(tuple(int(i==u)-int(i==v) for i in range(n))
                                for u,v in self.roots)
        self.alpha_gamma={}
        self.beta={}
        for c in range(min(r,s)+1):
            da,db=r-c,s-c
            if not (0<=da<=self.N and 0<=db<=self.N):continue
            ag=defaultdict(list)
            for G in combinations_with_replacement(range(self.N),c):
                wg=self.word_weight(G)
                for A in combinations(range(self.N),da):
                    wa=self.word_weight(A)
                    ag[tuple(a+b for a,b in zip(wa,wg))].append((A,G))
            bs=defaultdict(list)
            for B in combinations(range(self.N),db):
                bs[self.word_weight(B)].append(B)
            self.alpha_gamma[c]=dict(ag)
            self.beta[c]=dict(bs)

    def word_weight(self,word):
        return tuple(sum(self.root_weights[z][i] for z in word)
                     for i in range(self.n))

    def weight(self,basis):
        A,B,G=basis
        return self.word_weight(A+B+G)

    @lru_cache(None)
    def space(self,mu):
        mu=tuple(mu)
        out=[]
        for c,ag in self.alpha_gamma.items():
            bs=self.beta[c]
            for wag,pairs in ag.items():
                wb=tuple(x-y for x,y in zip(mu,wag))
                for B in bs.get(wb,()):
                    out.extend((A,B,G) for A,G in pairs)
        assert len(set(out))==len(out)
        return tuple(sorted(out))

    def fiber_dimension(self):
        direct=sum(sum(map(len,ag.values()))*sum(map(len,self.beta[c].values()))
                   for c,ag in self.alpha_gamma.items())
        formula=sum(comb(self.N,self.r-c)*comb(self.N,self.s-c)
                    *comb(self.N+c-1,c)
                    for c in range(min(self.r,self.s)+1)
                    if 0<=self.r-c<=self.N and 0<=self.s-c<=self.N)
        assert direct==formula
        return direct

    def linear(self,k,z):
        u,v=self.roots[z]
        out=[]
        if v==k:out.append((self.idx[u,k+1],-1))
        if u==k+1:out.append((self.idx[k,v],1))
        return out

    @lru_cache(maxsize=200000)
    def simple(self,k,basis):
        A,B,G=basis
        out=defaultdict(int)
        for position,z in enumerate(A):
            for t,c in self.linear(k,z):
                arr=list(A);arr[position]=t
                AA,sign=exterior(tuple(arr))
                if sign:out[AA,B,G]+=c*sign
        for position,z in enumerate(B):
            for t,c in self.linear(k,z):
                arr=list(B);arr[position]=t
                BB,sign=exterior(tuple(arr))
                if sign:out[A,BB,G]+=c*sign
        for position,z in enumerate(G):
            for t,c in self.linear(k,z):
                arr=list(G);arr[position]=t
                out[A,B,tuple(sorted(arr))]+=c
            if self.hessian:
                u,v=self.roots[z]
                coeff=-(int(u==k)-int(u==k+1))
                if coeff:
                    kk=self.idx[k,k+1]
                    GG=G[:position]+G[position+1:]
                    # gamma is even.  Move the new alpha across the old
                    # beta wedge, then sort the two exterior factors.
                    for za,zb in ((z,kk),(kk,z)):
                        AA,sa=exterior(A+(za,))
                        BB,sb=exterior(B+(zb,))
                        if sa and sb:
                            out[AA,BB,GG]+=coeff*((-1)**len(B))*sa*sb
        return clean(out)

    def simple_vec(self,k,vec):
        out=defaultdict(int)
        for basis,c in vec.items():
            for target,a in self.simple(k,basis).items():out[target]+=c*a
        return clean(out)

    @lru_cache(maxsize=200000)
    def root(self,u,v,basis):
        assert u<v
        if v==u+1:return self.simple(u,basis)
        # E_uv = [E_(u,u+1), E_(u+1,v)].
        out=defaultdict(int)
        for mid,c in self.root(u+1,v,basis).items():
            for target,a in self.simple(u,mid).items():out[target]+=c*a
        for mid,c in self.simple(u,basis).items():
            for target,a in self.root(u+1,v,mid).items():out[target]-=c*a
        return clean(out)

    def root_vec(self,u,v,vec):
        out=defaultdict(int)
        for basis,c in vec.items():
            for target,a in self.root(u,v,basis).items():out[target]+=c*a
        return clean(out)

    def simple_word(self,word,basis):
        vec={basis:1}
        for k in reversed(word):
            vec=self.simple_vec(k,vec)
            if not vec:break
        return vec

    def twisted_pbw(self,poly,shap,basis):
        total=defaultdict(Fraction)
        for word,c in poly.items():
            coefficient=Fraction(str(c))*((-1)**len(word))
            vec={basis:1}
            for z in reversed(word):
                v,u=shap.roots[z]
                vec=self.root_vec(u,v,vec)
                if not vec:break
            for target,a in vec.items():total[target]+=coefficient*a
        return clean(total)


def lie_checks(n):
    F=PositiveF(n,0,0)
    generators=[]
    for z in range(F.N):
        generators.extend([((z,),(),()),((),(z,),()),((),(),(z,))])
    tested=0
    for basis in generators:
        for i in range(n-1):
            for j in range(n-1):
                if abs(i-j)>1:
                    lhs=defaultdict(int)
                    for t,c in F.simple_word((i,j),basis).items():lhs[t]+=c
                    for t,c in F.simple_word((j,i),basis).items():lhs[t]-=c
                    assert not clean(lhs),(n,basis,i,j,'commutator',lhs)
                    tested+=1
                elif abs(i-j)==1:
                    lhs=defaultdict(int)
                    for word,m in [((i,i,j),1),((i,j,i),-2),((j,i,i),1)]:
                        for t,c in F.simple_word(word,basis).items():lhs[t]+=m*c
                    assert not clean(lhs),(n,basis,i,j,'Serre',lhs)
                    tested+=1
    return {'generator_relation_tests':tested,'passed':True}


def chart_checks(n):
    x={(u,v):sp.Symbol('x%d%d'%(u,v))
       for u in range(n) for v in range(u+1,n)}
    g=sp.eye(n)
    for (u,v),value in x.items():g[v,u]=value
    gi=g.inv()
    count=0
    for k in range(n-1):
        e=sp.zeros(n);e[k,k+1]=1
        adj=gi*e*g
        upper=sp.Matrix(n,n,lambda i,j:adj[i,j] if i<=j else 0)
        delta=-e*g+g*upper
        for (u,v),value in x.items():
            expected=(-(x[u,k+1] if v==k else 0)
                      +(x[k,v] if u==k+1 else 0)
                      +(int(u==k)-int(u==k+1))*value*x[k,k+1])
            assert sp.expand(delta[v,u]-expected)==0
            count+=1
    return {'symbolic_chart_entries_checked':count,'passed':True}


def matrix(F,B,signs,q):
    source=[(w,F.space(tuple(-x for x in B.dotwt[w])))
            for w in B.bylen[q]]
    target=[(w,F.space(tuple(-x for x in B.dotwt[w])))
            for w in B.bylen[q+1]]
    si={};ti={};ns=nt=0
    for w,basis in source:si[w]=ns;ns+=len(basis)
    target_index={}
    for w,basis in target:
        ti[w]=nt;target_index[w]={x:i for i,x in enumerate(basis)};nt+=len(basis)
    cols=[defaultdict(Fraction) for _ in range(ns)]
    for w,basis in source:
        if not basis:continue
        for v in B.covers[w]:
            if not target_index[v]:continue
            poly=B.maps[w,v]
            for j,b in enumerate(basis):
                image=F.twisted_pbw(poly,B.S,b)
                for t,c in image.items():
                    assert t in target_index[v],('wrong_target',w,v,t)
                    cols[si[w]+j][ti[v]+target_index[v][t]]+=signs[w,v]*c
    cols=[clean(c) for c in cols]
    return {'rows':nt,'cols':ns,'columns':cols,
            'source_blocks':[[list(inverse(w)),len(bs)] for w,bs in source if bs],
            'target_blocks':[[list(inverse(w)),len(bs)] for w,bs in target if bs]}


def compose_zero(A,B):
    """Exactly check A*B, where columns are rational sparse dictionaries."""
    assert B['rows']==A['cols']
    products=0
    for j,col in enumerate(B['columns']):
        result=defaultdict(Fraction)
        for k,c in col.items():
            for i,a in A['columns'][k].items():
                result[i]+=c*a;products+=1
        assert not clean(result),('d_squared',j,clean(result))
    return products


def modular_rank(M,p):
    """Independent sparse column elimination, retaining original pivot columns."""
    pivots={};selected=[]
    for j,col in enumerate(M['columns']):
        v={i:(c.numerator*pow(c.denominator,-1,p))%p
           for i,c in col.items()}
        v={i:c for i,c in v.items() if c}
        while v:
            i=min(v)
            if i not in pivots:
                inv=pow(v[i],-1,p)
                pivots[i]={r:(a*inv)%p for r,a in v.items()}
                selected.append(j)
                break
            c=v[i]
            for r,a in pivots[i].items():
                t=(v.get(r,0)-c*a)%p
                if t:v[r]=t
                else:v.pop(r,None)
    return len(pivots),sorted(pivots),selected


def exact_small_rank(M):
    a=sp.zeros(M['rows'],M['cols'])
    for j,col in enumerate(M['columns']):
        for i,c in col.items():a[i,j]=sp.Rational(c.numerator,c.denominator)
    return a.rank()


def matrix_digest(M):
    data=json.dumps({'shape':[M['rows'],M['cols']],
                     'columns':[[[i,str(c)] for i,c in sorted(col.items())]
                                for col in M['columns']]},separators=(',',':'))
    return hashlib.sha256(data.encode()).hexdigest()


def diagnostic(B):
    F=PositiveF(4,3,3)
    idx=F.idx
    source=((idx[1,2],idx[1,3]),(idx[0,2],idx[1,2]),(idx[1,2],))
    target=((idx[0,2],idx[1,2],idx[1,3]),
            (idx[0,2],idx[1,2],idx[1,3]),())
    expression=[((2,1,0),-12),((1,2,0),16),
                ((0,2,1),9),((0,1,2),-12)]
    image=defaultdict(int)
    for word,c in expression:
        for t,a in F.simple_word(word,source).items():image[t]+=c*a
    assert clean(image)=={target:16},clean(image)
    p=(1,3,0,2);pp=(2,3,0,1)
    w,v=inverse(p),inverse(pp)
    assert v in B.covers[w]
    negative_poly=defaultdict(lambda:sp.Rational(0))
    for word,c in expression:
        fword=tuple(B.S.idx[k+1,k] for k in word)
        for ww,a in B.S.canonical(fword).items():negative_poly[ww]+=c*a
    negative_poly=clean(negative_poly)
    assert negative_poly==B.maps[w,v],('diagnostic_poly',negative_poly,B.maps[w,v])
    assert sum(c for _,c in expression)==1
    # Independent simple-word deletion formula for each raising operator.
    z=tuple(B.lam[p[i]]-p[i] for i in range(4))
    for k in range(3):
        result=defaultdict(lambda:sp.Rational(0))
        for word,c in expression:
            for pos,letter in enumerate(word):
                if letter!=k:continue
                suffix=word[pos+1:]
                pairing=sum(2*int(t==k)-int(abs(t-k)==1) for t in suffix)
                factor=z[k]-z[k+1]-1-pairing
                remaining=word[:pos]+word[pos+1:]
                fword=tuple(B.S.idx[t+1,t] for t in remaining)
                for ww,a in B.S.canonical(fword).items():result[ww]+=c*factor*a
        assert not clean(result),('diagnostic_singular',k,result)
    bad=PositiveF(4,3,3,hessian=False)
    source_space=F.space(tuple(-x for x in B.dotwt[w]))
    assert len(source_space)==2
    assert all(len(b[2])==1 for b in source_space)
    for b in source_space:
        image=defaultdict(int)
        for word,c in expression:
            for t,a in bad.simple_word(word,b).items():image[t]+=c*a
        assert not clean(image)
    return {'arrow_note_p':[list(p),list(pp)],'source_dimension':2,
            'all_source_gamma_degrees':[len(b[2]) for b in source_space],
            'displayed_coefficient':16,'coefficient_sum':1,
            'negative_verma_polynomial_matches_existing_cache':True,
            'simple_word_singular_equations_passed':True,
            'without_hessian_entire_arrow_zero':True,'passed':True}


def run_case(n,r,s,B,signs,p,hessian=True):
    start=time.monotonic()
    d=r+s-2
    F=PositiveF(n,r,s,hessian=hessian)
    incoming=matrix(F,B,signs,d-1)
    outgoing=matrix(F,B,signs,d)
    products=compose_zero(outgoing,incoming)
    ri,_,_=modular_rank(incoming,p)
    ro,_,_=modular_rank(outgoing,p)
    result={'n':n,'r':r,'s':s,'positive_HH_degree':2,'cohomological_degree':d,
            'hessian':hessian,'fiber_dimension':F.fiber_dimension(),
            'chain_dimensions':[incoming['cols'],incoming['rows'],outgoing['rows']],
            'prime':p,'modular_ranks':[ri,ro],
            'rational_cohomology_dimension_upper_bound':incoming['rows']-ri-ro,
            'exact_d_squared_zero':True,'exact_composition_scalar_products':products,
            'incoming_matrix_sha256':matrix_digest(incoming),
            'outgoing_matrix_sha256':matrix_digest(outgoing),
            'source_blocks':incoming['source_blocks'],
            'center_blocks':incoming['target_blocks'],
            'target_blocks':outgoing['target_blocks']}
    if n==4:
        qi,qo=exact_small_rank(incoming),exact_small_rank(outgoing)
        assert (qi,qo)==(ri,ro)
        result['exact_rational_ranks']=[qi,qo]
        result['exact_rational_cohomology_dimension']=incoming['rows']-qi-qo
    result['seconds']=round(time.monotonic()-start,3)
    PositiveF.simple.cache_clear();PositiveF.root.cache_clear();PositiveF.space.cache_clear()
    return result


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--n',type=int,default=4)
    ap.add_argument('--case',action='append',required=True,help='r,s (repeatable)')
    ap.add_argument('--cache',required=True)
    ap.add_argument('--prime',type=int,default=1009)
    ap.add_argument('--output',required=True)
    ap.add_argument('--omit-hessian-comparison',action='store_true')
    args=ap.parse_args()
    highest=(2,)+(0,)*(args.n-2)+(-2,)
    B=TypeABGGMaps(args.n,highest)
    B.maps=load_maps(args.cache)
    assert set(B.maps)==set(B.edges),'Incomplete BGG cache'
    signs,sign_info=deterministic_signs(B)
    # Abelianization kills every non-simple root vector.  At each homogeneous
    # weight, the surviving simple-root PBW monomial has coefficient one.
    abelian=[]
    for edge,poly in B.maps.items():
        coefficient=sum(c for word,c in poly.items()
                        if all(B.S.roots[z][0]==B.S.roots[z][1]+1 for z in word))
        assert coefficient==1,('abelianization_normalization',edge,coefficient)
        abelian.append(str(coefficient))
    result={'status':'PASS','method':'Independent positive-root chart action with exact sparse rational matrices',
            'n':args.n,'highest_weight_e':list(highest),
            'source_sha256':{Path(__file__).name:hashlib.sha256(Path(__file__).read_bytes()).hexdigest()},
            'operator_cache':args.cache,
            'operator_cache_sha256':hashlib.sha256(Path(args.cache).read_bytes()).hexdigest(),
            'sign_system':sign_info,'all_edge_abelianization_coefficients_one':len(abelian),
            'chart_check':chart_checks(args.n),'lie_relations':lie_checks(args.n),'cases':[]}
    if args.n==4:result['diagnostic']=diagnostic(B)
    for item in args.case:
        r,s=map(int,item.split(','))
        rec=run_case(args.n,r,s,B,signs,args.prime)
        assert rec['rational_cohomology_dimension_upper_bound']==0,rec
        result['cases'].append(rec)
        print(json.dumps(rec),flush=True)
    if args.n==4 and not args.omit_hessian_comparison:
        result['without_hessian']=run_case(4,3,3,B,signs,args.prime,hessian=False)
        print('without_hessian',json.dumps(result['without_hessian']),flush=True)
    Path(args.output).write_text(json.dumps(result,indent=2)+'\n')
    print('PASS',args.output,flush=True)


if __name__=='__main__':main()
