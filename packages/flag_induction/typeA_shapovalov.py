from functools import lru_cache
from collections import defaultdict
import sympy as sp

class TypeAShapovalov:
    def __init__(self,n):
        self.n=n
        # negative root E_{a,b}, a>b, index; order by height then b,a
        roots=[(a,b) for b in range(n) for a in range(b+1,n)]
        roots=sorted(roots,key=lambda r:(r[0]-r[1],r[1],r[0]))
        self.roots=roots
        self.idx={r:i for i,r in enumerate(roots)}
        self.deg=[self.root_degree(r) for r in roots]
    def root_degree(self,r):
        a,b=r
        return tuple(1 if b<=i<a else 0 for i in range(self.n-1))
    def bracket(self,x,y):
        a,b=self.roots[x]; c,d=self.roots[y]
        out=[]
        if b==c:
            r=(a,d)
            if a>d: out.append((self.idx[r],1))
        if d==a:
            r=(c,b)
            if c>b: out.append((self.idx[r],-1))
        # combine if same
        D=defaultdict(int)
        for z,c0 in out:D[z]+=c0
        return tuple((z,c0) for z,c0 in D.items() if c0)
    @lru_cache(None)
    def canonical(self,word):
        word=tuple(word)
        # find first inversion in root indices (already encode PBW order)
        for k in range(len(word)-1):
            if word[k]>word[k+1]:
                x,y=word[k],word[k+1]
                # xy = yx + [x,y]
                D=defaultdict(lambda: sp.Rational(0))
                wswap=word[:k]+(y,x)+word[k+2:]
                for w,c in self.canonical(wswap).items():D[w]+=c
                for z,c0 in self.bracket(x,y):
                    wb=word[:k]+(z,)+word[k+2:]
                    for w,c in self.canonical(wb).items():D[w]+=c0*c
                return dict(D)
        return {word:sp.Rational(1)}
    def partitions(self,deg):
        deg=tuple(deg);out=[]
        def rec(rem,start,acc):
            if all(x==0 for x in rem):out.append(tuple(acc));return
            for z in range(start,len(self.roots)):
                rd=self.deg[z]
                if all(rd[i]<=rem[i] for i in range(self.n-1)):
                    rec(tuple(rem[i]-rd[i] for i in range(self.n-1)),z,acc+(z,))
        rec(deg,0,())
        return out
    def e_on_word(self,i,word,lam):
        # i=0..n-2, e_i=E_{i,i+1}; lam e-coordinate tuple
        D=defaultdict(lambda: sp.Rational(0))
        for t,z in enumerate(word):
            a,b=self.roots[z]
            # [e_i, f_ab]
            if a==i+1 and b==i:
                # h_i at position; move through suffix then act
                suffix=word[t+1:]
                # current weight on suffix*v is lam - sum positive roots of suffix
                w=list(lam)
                for zz in suffix:
                    aa,bb=self.roots[zz]; w[bb]-=1; w[aa]+=1  # subtract beta=e_b-e_a
                scalar=w[i]-w[i+1]
                base=word[:t]+word[t+1:]
                for cw,c in self.canonical(base).items():D[cw]+=scalar*c
            else:
                # delta_{i+1,a} E_{i,b}
                if a==i+1 and i>b:
                    nz=self.idx[(i,b)]
                    base=word[:t]+(nz,)+word[t+1:]
                    for cw,c in self.canonical(base).items():D[cw]+=c
                # - delta_{b,i} E_{a,i+1}
                if b==i and a>i+1:
                    nz=self.idx[(a,i+1)]
                    base=word[:t]+(nz,)+word[t+1:]
                    for cw,c in self.canonical(base).items():D[cw]-=c
        return {w:c for w,c in D.items() if c}
    def singular_vector(self,lam,delta):
        basis=self.partitions(delta)
        rowkeys=[]; blocks=[]
        for i in range(self.n-1):
            dd=list(delta);dd[i]-=1
            if dd[i]<0: continue
            cod=self.partitions(tuple(dd)); codidx={w:k for k,w in enumerate(cod)}
            blocks.append((i,cod,codidx))
            rowkeys += [(i,w) for w in cod]
        ridx={x:k for k,x in enumerate(rowkeys)}
        M=sp.zeros(len(rowkeys),len(basis))
        for j,w in enumerate(basis):
            for i,cod,codidx in blocks:
                for ww,c in self.e_on_word(i,w,lam).items():
                    M[ridx[(i,ww)],j]+=c
        ns=M.nullspace()
        return basis,M,ns

def eweight_to_degree(delta):
    s=0;out=[]
    for x in delta[:-1]:s+=x;out.append(s)
    return tuple(out)

if __name__=='__main__':
    S=TypeAShapovalov(6)
    tests=[
      ('S8a',(-2,-5,-1,4,0,4),(0,0,1,0,-1,0)),
      ('S7',(-3,-3,3,-3,2,4),(0,2,0,-2,0,0)),
      ('S11a',(-1,-5,-2,1,5,2),(0,0,0,1,0,-1)),
    ]
    for name,lam,d in tests:
        deg=eweight_to_degree(d)
        basis,M,ns=S.singular_vector(lam,deg)
        print('\n',name,'deg',deg,'PBW',len(basis),'rank',M.rank(),'nullity',len(ns))
        if ns:
            v=ns[0]
            for w,c in zip(basis,v):
                if c: print(c,[S.roots[z] for z in w])
