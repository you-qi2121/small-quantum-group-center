from itertools import permutations
from collections import defaultdict
import sympy as sp
from typeA_shapovalov import TypeAShapovalov,eweight_to_degree

class TypeABGGMaps:
    def __init__(self,n,lam):
        self.n=n; self.lam=tuple(lam); self.S=TypeAShapovalov(n)
        self.rho2=tuple(n-1-2*i for i in range(n))
        self.verts=list(permutations(range(n)))
        self.length={p:self.invlen(p) for p in self.verts}
        self.bylen=defaultdict(list)
        for p in self.verts:self.bylen[self.length[p]].append(p)
        self.dotwt={p:self.dot(p) for p in self.verts}
        self.covers={p:list(self._covers(p)) for p in self.verts}
        self.edges=[(p,q) for p in self.verts for q in self.covers[p]]
        self.diamonds=self._diamonds()
        self.maps={}
        self._init_simple()
    def invlen(self,p): return sum(p[i]>p[j] for i in range(self.n) for j in range(i+1,self.n))
    def perm(self,v,p):
        o=[0]*self.n
        for i in range(self.n):o[p[i]]=v[i]
        return tuple(o)
    def dot(self,p):
        v=tuple(2*self.lam[i]+self.rho2[i] for i in range(self.n));q=self.perm(v,p)
        return tuple((q[i]-self.rho2[i])//2 for i in range(self.n))
    def _covers(self,p):
        l=self.length[p]
        for i in range(self.n):
            for j in range(i+1,self.n):
                q=list(p);q[i],q[j]=q[j],q[i];q=tuple(q)
                if self.length.get(q,self.invlen(q))==l+1:yield q
    def _diamonds(self):
        ds=[]
        # rank-2 intervals
        for s in self.verts:
            if self.length[s]>self.n*(self.n-1)//2-2:continue
            ups=defaultdict(list)
            for t in self.covers[s]:
                for u in self.covers[t]:ups[u].append(t)
            for u,ts in ups.items():
                if len(ts)==2:
                    ds.append((s,ts[0],u,ts[1]))
        return ds
    def diffdeg(self,e):
        s,t=e; d=tuple(self.dotwt[s][i]-self.dotwt[t][i] for i in range(self.n))
        return eweight_to_degree(d)
    def _init_simple(self):
        for e in self.edges:
            deg=self.diffdeg(e); supp=[i for i,x in enumerate(deg) if x]
            if len(supp)==1:
                i=supp[0];z=self.S.idx[(i+1,i)]
                self.maps[e]={(z,)*deg[i]:sp.Rational(1)}
    def mul(self,A,B):
        D=defaultdict(lambda:sp.Rational(0))
        for wa,ca in A.items():
            for wb,cb in B.items():
                for w,c in self.S.canonical(tuple(wa)+tuple(wb)).items():D[w]+=ca*cb*c
        return {w:c for w,c in D.items() if c}
    def solve_division(self,known, rhs, deg, side):
        basis=self.S.partitions(deg)
        if not basis: raise RuntimeError(('empty basis',deg))
        lhs=[]
        for w in basis:
            P={w:sp.Rational(1)}
            lhs.append(self.mul(known,P) if side=='left' else self.mul(P,known))
        keys=sorted(set(rhs).union(*(set(x) for x in lhs)))
        A=sp.zeros(len(keys),len(basis)); b=sp.zeros(len(keys),1); idx={w:i for i,w in enumerate(keys)}
        for j,P in enumerate(lhs):
            for w,c in P.items():A[idx[w],j]=c
        for w,c in rhs.items():b[idx[w],0]=c
        sol=sp.linsolve((A,b))
        if sol is sp.EmptySet or not sol: raise RuntimeError(('no solution',deg,side,A.shape))
        tup=next(iter(sol))
        # expect unique; set any free symbols zero if present
        syms=set().union(*(x.free_symbols for x in tup))
        subs={s:0 for s in syms}
        vals=[sp.simplify(x.subs(subs)) for x in tup]
        out={w:c for w,c in zip(basis,vals) if c}
        return out
    def step(self,min_target_len=None,max_target_len=None,verbose=False):
        solved=0
        for s,t1,u,t2 in self.diamonds:
            es=[(s,t1),(t1,u),(s,t2),(t2,u)]
            mask=[e in self.maps for e in es]
            if sum(mask)!=3:continue
            k=mask.index(False); e=es[k]
            tl=self.length[e[1]]
            if min_target_len is not None and tl<min_target_len:continue
            if max_target_len is not None and tl>max_target_len:continue
            m0,m1,m2,m3=[self.maps.get(x) for x in es]
            if k==0:
                # m1 * X = m3*m2
                rhs=self.mul(m3,m2);known=m1;side='left'
            elif k==1:
                # X * m0 = m3*m2
                rhs=self.mul(m3,m2);known=m0;side='right'
            elif k==2:
                # m3 * X = m1*m0
                rhs=self.mul(m1,m0);known=m3;side='left'
            else:
                # X * m2 = m1*m0
                rhs=self.mul(m1,m0);known=m2;side='right'
            self.maps[e]=self.solve_division(known,rhs,self.diffdeg(e),side)
            solved+=1
            if verbose:print('solved',e,'targetlen',tl,'deg',self.diffdeg(e),'terms',len(self.maps[e]),flush=True)
        return solved
    def solve(self,min_target_len=None,max_target_len=None,maxround=100,verbose=False):
        for r in range(maxround):
            n=self.step(min_target_len,max_target_len,verbose)
            if verbose:print('round',r,'new',n,'maps',len(self.maps),flush=True)
            if not n:break
        return self.maps

if __name__=='__main__':
    B=TypeABGGMaps(6,(1,0,0,0,0,-1))
    print('verts',len(B.verts),'edges',len(B.edges),'diamonds',len(B.diamonds),'simple',len(B.maps),flush=True)
    B.solve(min_target_len=8,verbose=True)
    print('maps target 8',sum(B.length[t]==8 and (s,t) in B.maps for s,t in B.edges),'/',sum(B.length[t]==8 for s,t in B.edges))
    print('maps target 9',sum(B.length[t]==9 and (s,t) in B.maps for s,t in B.edges),'/',sum(B.length[t]==9 for s,t in B.edges))
