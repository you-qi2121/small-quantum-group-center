"""Integral normal form for the type-A center B-module E_{a+b}^{-2a}.

This is an independent implementation, avoiding ambient quotient Gaussian
elimination.  A basis is (U,G,M), where U is a symmetric monomial of upper
matrix units, G is an exterior monomial of upper matrix units, and M is an
exterior monomial of lower matrix units.  If s=len(U), then len(G)=b-s and
len(M)=a+s.  All action matrices have integer entries.

Convention: Delta(b) inserts b in the g-factor and inserts phi(b) in the
u/n factors, with no cross sign. This matches sl6_targeted_module.py. The
usual total-exterior convention is B-isomorphic via multiplication of its
g-degree r summand by (-1)^(r*(r-1)/2). The normal form rewrites a first
Borel g-factor beta as -phi(beta). Because the n images anticommute, this
rewriting is consistent with exterior antisymmetry and has no denominators.

Only Python's standard library is needed for this module.
"""
from collections import defaultdict
from functools import lru_cache
from fractions import Fraction
from itertools import combinations, combinations_with_replacement


def add_weight(a, b):
    return tuple(x+y for x,y in zip(a,b))


def sub_weight(a, b):
    return tuple(x-y for x,y in zip(a,b))


def exterior_sort(word):
    if len(set(word)) != len(word):
        return (), 0
    inversions = sum(word[i] > word[j]
                     for i in range(len(word)) for j in range(i+1,len(word)))
    return tuple(sorted(word)), (-1 if inversions % 2 else 1)


class WeightSpace:
    def __init__(self, basis):
        self.basis = basis
        self.idx = {v:i for i,v in enumerate(basis)}
        self.dim = len(basis)


class NormalFormE:
    """E_{a+b}^{-2a} for sl_n, over Z (p=None) or F_p.

    Public action_root/apply_root_vec methods use the same signatures as
    the old TargetedE class. Basis tuples are different but canonical.
    """
    def __init__(self, n, a, b, p=None):
        if not (n >= 2 and a >= 0 and b >= 0):
            raise ValueError('Require n>=2 and a,b>=0')
        self.n,self.a,self.b,self.p = n,a,b,p
        self.j,self.k = a+b,-2*a
        self.zero = (0,)*n
        self.u_roots = tuple((i,j) for i in range(n) for j in range(i+1,n))
        self.n_roots = tuple((j,i) for i,j in self.u_roots)
        self.u_idx = {r:i for i,r in enumerate(self.u_roots)}
        self.n_idx = {r:i for i,r in enumerate(self.n_roots)}
        self.u_w = tuple(self.root_weight(r) for r in self.u_roots)
        self.n_w = tuple(self.root_weight(r) for r in self.n_roots)
        self.g_basis = (tuple(('n',r) for r in self.n_roots)
                        + tuple(('h',i) for i in range(n-1))
                        + tuple(('u',r) for r in self.u_roots))
        self.g_idx = {x:i for i,x in enumerate(self.g_basis)}
        self.g_positive_offset = len(self.n_roots)+n-1
        self.cache = {}
        self.action_cache = {}
        self._ug = {}
        for s in range(b+1):
            pairs = defaultdict(list)
            for U in combinations_with_replacement(range(len(self.u_roots)), s):
                wu = self.word_weight(U,self.u_w)
                for G in combinations(range(len(self.u_roots)), b-s):
                    wg = self.word_weight(G,self.u_w)
                    pairs[add_weight(wu,wg)].append((U,G))
            self._ug[s] = dict(pairs)

    def root_weight(self, root):
        a,b=root
        wt=[0]*self.n; wt[a]+=1; wt[b]-=1
        return tuple(wt)

    def word_weight(self, word, weights):
        return tuple(sum(weights[j][i] for j in word) for i in range(self.n))

    @lru_cache(None)
    def exterior_n_by_weight(self, degree):
        out=defaultdict(list)
        if 0 <= degree <= len(self.n_roots):
            for M in combinations(range(len(self.n_roots)),degree):
                out[self.word_weight(M,self.n_w)].append(M)
        return dict(out)

    def space(self, mu):
        mu=tuple(mu)
        if mu not in self.cache:
            out=[]
            for s in range(self.b,-1,-1):
                fn=self.exterior_n_by_weight(self.a+s)
                for wug, pairs in self._ug[s].items():
                    for M in fn.get(sub_weight(mu,wug),()):
                        for U,G in pairs:
                            out.append((U,G,M))
            self.cache[mu]=WeightSpace(out)
        return self.cache[mu]

    @lru_cache(None)
    def bracket(self, x, y):
        """[E_x,E_y] as full g basis labels ('u'/'n',root) or ('h',i)."""
        a,b=x; c,d=y
        raw=defaultdict(int)
        if b==c: raw[(a,d)] += 1
        if d==a: raw[(c,b)] -= 1
        out=[]; diag=[0]*self.n
        for (i,j),v in raw.items():
            if not v: continue
            if i==j: diag[i]+=v
            else: out.append((('u' if i<j else 'n',(i,j)),v))
        total=0
        for i in range(self.n-1):
            total += diag[i]
            if total: out.append((('h',i),total))
        return tuple(out)

    @lru_cache(None)
    def act_u(self,x,u):
        return tuple((self.u_idx[be[1]],c) for be,c in self.bracket(x,self.u_roots[u])
                     if be[0]=='u')

    @lru_cache(None)
    def act_n(self,x,m):
        return tuple((self.n_idx[be[1]],c) for be,c in self.bracket(x,self.n_roots[m])
                     if be[0]=='n')

    @lru_cache(None)
    def phi(self,be):
        """Adjoint endomorphism of n as n tensor u, integral trace-dual basis."""
        typ,z=be; out=[]
        if typ=='n':
            for inp in range(len(self.n_roots)):
                for target,c in self.act_n(z,inp):
                    out.append((target,inp,c))
        elif typ=='h':
            i=z
            for m,(a,b) in enumerate(self.n_roots):
                eig=int(a==i)-int(b==i)-int(a==i+1)+int(b==i+1)
                if eig: out.append((m,m,eig))
        else:
            raise ValueError('phi only accepts Borel basis elements')
        return tuple(out)

    @lru_cache(None)
    def normal_form_ambient(self,U,G,M):
        """Integral reduction of a sorted full-g wedge ambient basis element."""
        if not G or G[0]>=self.g_positive_offset:
            return { (U,tuple(g-self.g_positive_offset for g in G),M):1 }
        be=self.g_basis[G[0]]
        out=defaultdict(int)
        for ni,ui,c in self.phi(be):
            newM,sign=exterior_sort((ni,)+M)
            if not sign: continue
            newU=tuple(sorted((ui,)+U))
            for w,v in self.normal_form_ambient(newU,G[1:],newM).items():
                out[w] -= c*sign*v
        return {w:v for w,v in out.items() if v}

    @lru_cache(None)
    def action_basis(self,x,basis):
        """Integral negative-root action on a normal-form basis vector."""
        U,G,M=basis
        out=defaultdict(int)
        for pos,u in enumerate(U):
            for v,c in self.act_u(x,u):
                arr=list(U);arr[pos]=v
                out[(tuple(sorted(arr)),G,M)] += c
        for pos,m in enumerate(M):
            for v,c in self.act_n(x,m):
                arr=list(M);arr[pos]=v
                newM,sign=exterior_sort(tuple(arr))
                if sign: out[(U,G,newM)] += c*sign
        for pos,g in enumerate(G):
            for be,c in self.bracket(x,self.u_roots[g]):
                if be[0]=='u':
                    arr=list(G);arr[pos]=self.u_idx[be[1]]
                    newG,sign=exterior_sort(tuple(arr))
                    if sign: out[(U,newG,M)] += c*sign
                else:
                    # Move new Borel factor to first position, then use
                    # beta*(remaining G,M) = -phi(beta)*(remaining G,M).
                    cross_sign = -1 if pos%2==0 else 1
                    newG=G[:pos]+G[pos+1:]
                    for ni,ui,cphi in self.phi(be):
                        newM,sign=exterior_sort((ni,)+M)
                        if sign:
                            newU=tuple(sorted((ui,)+U))
                            out[(newU,newG,newM)] += c*cphi*sign*cross_sign
        return {w:v for w,v in out.items() if v}

    def action_root(self,x,mu):
        x=tuple(x);mu=tuple(mu);key=(x,mu)
        if key not in self.action_cache:
            src=self.space(mu)
            nu=add_weight(mu,self.root_weight(x));tgt=self.space(nu)
            cols=[]
            for basis in src.basis:
                image=self.action_basis(x,basis)
                if self.p is None:
                    cols.append({tgt.idx[w]:c for w,c in image.items() if c})
                else:
                    cols.append({tgt.idx[w]:c%self.p for w,c in image.items() if c%self.p})
            self.action_cache[key]=(nu,tgt,cols)
        return self.action_cache[key]

    def apply_root_vec(self,x,mu,vec):
        nu,tgt,cols=self.action_root(x,mu)
        out=defaultdict(int)
        for j,c0 in vec.items():
            for i,c in cols[j].items():
                out[i] += c0*c
        if self.p is not None:
            return nu,{i:c%self.p for i,c in out.items() if c%self.p}
        return nu,{i:c for i,c in out.items() if c}


class TargetedE(NormalFormE):
    """Compatibility constructor TargetedE(j,k,p=1000003,n=6)."""
    def __init__(self,j,k,p=1000003,n=6):
        if k%2: raise ValueError('k must be even')
        super().__init__(n,-k//2,j+k//2,p)


def poly_action(E,mu,vec,poly,shap):
    """Act by a PBW polynomial over Q (p=None) or F_p.

    Rational coefficients may be Python Fractions, Sympy rationals, integers,
    or strings containing exact rational numbers. No floating arithmetic.
    """
    total=defaultdict(int);final_mu=None
    for word,coefficient in poly.items():
        coefficient=Fraction(str(coefficient))
        if E.p is not None:
            coefficient=(coefficient.numerator
                         *pow(coefficient.denominator,-1,E.p))%E.p
        curmu=tuple(mu);cur=dict(vec)
        for z in reversed(word):
            curmu,cur=E.apply_root_vec(shap.roots[z],curmu,cur)
            if not cur: break
        if cur:
            if final_mu is None: final_mu=curmu
            assert final_mu==curmu,'PBW polynomial must be weight homogeneous'
            for i,c in cur.items(): total[i]+=coefficient*c
    if E.p is not None:
        return final_mu,{i:c%E.p for i,c in total.items() if c%E.p}
    return final_mu,{i:c for i,c in total.items() if c}

