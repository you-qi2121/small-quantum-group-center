"""Exact audit of the transpose-reversal automorphism on the normal-form module.

Run: python audit_typeA_diagram_symmetry.py
Checks are deterministic and over Z; no finite-field substitutions are used.
"""
from collections import defaultdict
from itertools import permutations
import json
from typeA_normal_form import NormalFormE,exterior_sort


def dot(p,lam):
    n=len(p);rho2=tuple(n-1-2*i for i in range(n))
    v=tuple(2*lam[i]+rho2[i] for i in range(n));out=[0]*n
    for i in range(n):out[p[i]]=v[i]
    return tuple((out[i]-rho2[i])//2 for i in range(n))


def invlen(p):
    return sum(p[i]>p[j] for i in range(len(p)) for j in range(i+1,len(p)))


def sigma_basis(E,basis):
    U,G,M=basis
    def refl(x):return E.n-1-x[1],E.n-1-x[0]
    newU=tuple(sorted(E.u_idx[refl(E.u_roots[z])] for z in U))
    newG,sg=exterior_sort(tuple(E.u_idx[refl(E.u_roots[z])] for z in G))
    newM,sm=exterior_sort(tuple(E.n_idx[refl(E.n_roots[z])] for z in M))
    sign=(-1)**(len(U)+len(G)+len(M))*sg*sm
    return (newU,newG,newM),sign


def main():
    E=NormalFormE(6,8,3)
    lam=(1,1,0,0,0,-2)
    dual=tuple(-x for x in reversed(lam))
    dims=[0]*16;dual_dims=[0]*16
    samples=[];per_s=defaultdict(int)
    for p in permutations(range(6)):
        q=invlen(p)
        S=E.space(dot(p,lam));dims[q]+=S.dim
        dual_dims[q]+=E.space(dot(p,dual)).dim
        for v in S.basis:
            s=len(v[0])
            if per_s[s]<4:
                per_s[s]+=1;samples.append(v)
    assert dims==dual_dims,(dims,dual_dims)
    checked=0
    for basis in samples:
        sb,sg=sigma_basis(E,basis)
        ssb,ssg=sigma_basis(E,sb)
        assert ssb==basis and ssg*sg==1
        wt=E.word_weight(basis[0],E.u_w)
        wt=tuple(wt[i]+E.word_weight(basis[1],E.u_w)[i]
                 +E.word_weight(basis[2],E.n_w)[i] for i in range(E.n))
        swt=tuple(-x for x in reversed(wt))
        assert sb in E.space(swt).idx
        for x in E.n_roots:
            lhs=defaultdict(int)
            for v,c in E.action_basis(x,basis).items():
                sv,s=sigma_basis(E,v);lhs[sv]+=c*s
            rx=(E.n-1-x[1],E.n-1-x[0])
            # sigma(E_x)=-E_rx.
            rhs={v:-sg*c for v,c in E.action_basis(rx,sb).items()}
            lhs={v:c for v,c in lhs.items() if c}
            assert lhs==rhs,(basis,x,lhs,rhs)
            checked+=1
    result={'status':'PASS','n':6,'a':8,'b':3,
            'lambda':lam,'dual_lambda':dual,
            'chain_dimensions':dims,'dual_chain_dimensions':dual_dims,
            'sample_counts_by_s':dict(per_s),
            'exact_intertwining_checks':checked,
            'exact_involution_checks':len(samples)}
    with open('audit_typeA_diagram_symmetry.json','w') as f:json.dump(result,f,indent=2)
    print(json.dumps(result,indent=2))


if __name__=='__main__':main()
