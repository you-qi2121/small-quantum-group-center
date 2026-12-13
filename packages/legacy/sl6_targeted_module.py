from itertools import combinations, combinations_with_replacement
from collections import defaultdict
import numpy as np

N=6
P=1000003

# positive u roots E_ij i<j, negative n roots E_ab a>b
u_roots=[(i,j) for i in range(N) for j in range(i+1,N)]
n_roots=[(j,i) for i,j in u_roots]
u_idx={r:i for i,r in enumerate(u_roots)}
n_idx={r:i for i,r in enumerate(n_roots)}
# g basis: negatives, h_i, positives
g_basis=[('n',r) for r in n_roots]+[('h',i) for i in range(N-1)]+[('u',r) for r in u_roots]
g_idx={x:i for i,x in enumerate(g_basis)}

def rootwt(r):
    a,b=r; v=[0]*N; v[a]+=1; v[b]-=1; return tuple(v)
u_w=[rootwt(r) for r in u_roots]
n_w=[rootwt(r) for r in n_roots]
g_w=[rootwt(x[1]) if x[0] in ('n','u') else (0,)*N for x in g_basis]

def wadd(*vs): return tuple(sum(v[i] for v in vs) for i in range(N))
def wsub(a,b): return tuple(a[i]-b[i] for i in range(N))

# factor bases by degree, grouped by weight
def sym_factor(weights,d):
    out=defaultdict(list)
    for t in combinations_with_replacement(range(len(weights)),d):
        out[wadd(*[weights[i] for i in t]) if d else (0,)*N].append(t)
    return out

def wedge_factor(weights,d):
    out=defaultdict(list)
    for t in combinations(range(len(weights)),d):
        out[wadd(*[weights[i] for i in t]) if d else (0,)*N].append(t)
    return out

SYM_U={d:sym_factor(u_w,d) for d in range(3)}
WEDGE_G={d:wedge_factor(g_w,d) for d in range(3)}
WEDGE_N={d:wedge_factor(n_w,d) for d in range(9,14)}
WEDGE_N[0]={(0,)*N:[()]}

# M_j^k component specs (udeg,gdeg,ndeg), with r=gdeg
def specs(j,k):
    ans=[]
    maxr=j+k//2
    for r in range(maxr+1):
        ud=j-r+k//2; nd=j-r
        if ud>=0 and nd>=0 and nd<=15 and ud<=2 and r<=2:
            ans.append((ud,r,nd))
    return ans

def basis_weight(j,k,mu):
    out=[]
    for ci,(ud,gd,nd) in enumerate(specs(j,k)):
        FU=SYM_U[ud]; FG=WEDGE_G[gd]; FN=WEDGE_N[nd]
        # iterate smaller pairs
        for wu,Us in FU.items():
            for wg,Gs in FG.items():
                wn=wsub(wsub(mu,wu),wg)
                Ns=FN.get(wn)
                if not Ns: continue
                for U in Us:
                    for G in Gs:
                        for M in Ns:
                            out.append((ci,U,G,M))
    return out

# bracket of matrix unit x=E_ab with g basis element, return list (gindex,coeff)
def bracket_matrix_with_g(x, ge):
    a,b=x; typ,z=ge
    if typ=='h':
        i=z
        # [E_ab,h_i] = -(root(h_i)) E_ab
        eig=(1 if a==i else 0)-(1 if b==i else 0)-(1 if a==i+1 else 0)+(1 if b==i+1 else 0)
        return [(g_idx[('n',x)],-eig)] if x in n_idx and eig else []
    c,d=z
    terms=defaultdict(int)
    if b==c:
        if a==d:
            # E_aa diagonal term later combined with second possibly
            terms[('diag',a)]+=1
        else: terms[('mat',(a,d))]+=1
    if d==a:
        if c==b: terms[('diag',c)]-=1
        else: terms[('mat',(c,b))]-=1
    out=[]
    # diagonal coefficients sum zero; convert diag vector to h
    diag=[0]*N
    for (tt,z0),coef in terms.items():
        if tt=='diag': diag[z0]+=coef
        elif coef:
            r=z0
            if r[0]<r[1]: out.append((g_idx[('u',r)],coef))
            elif r[0]>r[1]: out.append((g_idx[('n',r)],coef))
    if any(diag):
        # diag d with sum0, coefficients c_i for h_i satisfy c0=d0,c_i=c_{i-1}+d_i
        c=0
        for i in range(N-1):
            c += diag[i]
            if c: out.append((g_idx[('h',i)],c))
    return out

def act_x_u(x,idx):
    # projected bracket [x,E_ij] to u
    a,b=x; c,d=u_roots[idx]; out=defaultdict(int)
    if b==c:
        r=(a,d)
        if r[0]<r[1]: out[u_idx[r]]+=1
    if d==a:
        r=(c,b)
        if r[0]<r[1]: out[u_idx[r]]-=1
    return dict(out)

def act_x_n(x,idx):
    a,b=x; c,d=n_roots[idx]; out=defaultdict(int)
    if b==c:
        r=(a,d)
        if r[0]>r[1]: out[n_idx[r]]+=1
    if d==a:
        r=(c,b)
        if r[0]>r[1]: out[n_idx[r]]-=1
    return dict(out)

def wedge_replace(tup,pos,new):
    arr=list(tup);arr[pos]=new
    if len(set(arr))<len(arr):return None,0
    inv=sum(arr[i]>arr[j] for i in range(len(arr)) for j in range(i+1,len(arr)))
    return tuple(sorted(arr)), (-1 if inv%2 else 1)

def act_x_basis(x,b):
    ci,U,G,M=b; out=defaultdict(int)
    for pos,idx in enumerate(U):
        for ni,c in act_x_u(x,idx).items():
            arr=list(U);arr[pos]=ni;U2=tuple(sorted(arr))
            out[(ci,U2,G,M)]+=c
    for pos,idx in enumerate(G):
        for ni,c in bracket_matrix_with_g(x,g_basis[idx]):
            G2,s=wedge_replace(G,pos,ni)
            if s: out[(ci,U,G2,M)]+=c*s
    for pos,idx in enumerate(M):
        for ni,c in act_x_n(x,idx).items():
            M2,s=wedge_replace(M,pos,ni)
            if s: out[(ci,U,G,M2)]+=c*s
    return {z:c for z,c in out.items() if c}

# b basis: negative roots and h_i. phi(b)=sum ad_b(n_input) \otimes dual(input)
def b_elements():
    return [('n',r) for r in n_roots]+[('h',i) for i in range(N-1)]

def b_weight(be):
    return rootwt(be[1]) if be[0]=='n' else (0,)*N

def phi(be):
    out=[]
    typ,z=be
    if typ=='n':
        x=z
        for inp_idx,inp in enumerate(n_roots):
            for out_idx,c in act_x_n(x,inp_idx).items():
                dual=u_idx[(inp[1],inp[0])]
                out.append((out_idx,dual,c))
    else:
        i=z
        for inp_idx,(a,b) in enumerate(n_roots):
            eig=(1 if a==i else 0)-(1 if b==i else 0)-(1 if a==i+1 else 0)+(1 if b==i+1 else 0)
            if eig:
                dual=u_idx[(b,a)]
                out.append((inp_idx,dual,eig))
    return out

def b_g_index(be): return g_idx[be]

# Insert relation from source basis into target M_jk
def insert_relation(src, be, target_specs):
    sci,U,G,M=src; sud,sgd,snd=specs_cur_source[sci]  # set by caller global hack
    out=defaultdict(int)
    # g insertion maps gd -> gd+1; find component
    t_spec=(sud,sgd+1,snd)
    if t_spec in target_specs:
        tci=target_specs.index(t_spec)
        gi=b_g_index(be)
        arr=(gi,)+G
        if len(set(arr))==len(arr):
            inv=sum(arr[i]>arr[j] for i in range(len(arr)) for j in range(i+1,len(arr)))
            G2=tuple(sorted(arr)); s=-1 if inv%2 else 1
            out[(tci,U,G2,M)]+=s
    # phi insertion maps u+1,n+1, g same
    t_spec=(sud+1,sgd,snd+1)
    if t_spec in target_specs:
        tci=target_specs.index(t_spec)
        for ni,ui,c in phi(be):
            U2=tuple(sorted((ui,)+U))
            arr=(ni,)+M
            if len(set(arr))<len(arr): continue
            inv=sum(arr[i]>arr[j] for i in range(len(arr)) for j in range(i+1,len(arr)))
            M2=tuple(sorted(arr));s=-1 if inv%2 else 1
            out[(tci,U2,G,M2)]+=c*s
    return {z:c for z,c in out.items() if c}

class QuotSpace:
    def __init__(self,j,k,mu,p=P):
        self.j=j;self.k=k;self.mu=tuple(mu);self.p=p
        self.basis=basis_weight(j,k,self.mu); self.idx={b:i for i,b in enumerate(self.basis)}
        td=len(self.basis)
        rows=[]
        global specs_cur_source
        specs_cur_source=specs(j-1,k)
        ts=specs(j,k)
        for be in b_elements():
            smu=wsub(self.mu,b_weight(be))
            for sb in basis_weight(j-1,k,smu):
                rel=insert_relation(sb,be,ts)
                row={self.idx[z]:c%p for z,c in rel.items() if z in self.idx and c%p}
                if row: rows.append(row)
        self.relations=rows
        self.piv,self.rref=self._rref(rows,td,p)
        self.free=[i for i in range(td) if i not in self.piv]
        self.freepos={c:i for i,c in enumerate(self.free)}
    @staticmethod
    def _rref(rows,n,p):
        A=[dict(r) for r in rows]
        piv=[]; rr=[]; col=0
        # sparse Gauss-Jordan, find pivots by columns
        active=A
        for col in range(n):
            q=next((q for q in range(len(active)) if active[q].get(col,0)%p),None)
            if q is None: continue
            r=active.pop(q); inv=pow(r[col]%p,-1,p); r={c:(v*inv)%p for c,v in r.items() if v%p};
            # eliminate from existing rr and active for true rref
            for lst in (rr,active):
                for ii,s in enumerate(lst):
                    fac=s.get(col,0)%p
                    if fac:
                        ns=dict(s)
                        for c,v in r.items():
                            nv=(ns.get(c,0)-fac*v)%p
                            if nv: ns[c]=nv
                            elif c in ns: del ns[c]
                        lst[ii]=ns
            piv.append(col);rr.append(r)
        # sort pivot rows by pivot
        prs=sorted(zip(piv,rr));return [x for x,_ in prs],[r for _,r in prs]
    @property
    def dim(self): return len(self.free)
    def reduce_vec(self,v):
        # v dict M index->coef; eliminate pivots using rref relation e_p + sum r_c e_c=0
        v={i:c%self.p for i,c in v.items() if c%self.p}
        for piv,row in zip(self.piv,self.rref):
            fac=v.get(piv,0)%self.p
            if fac:
                del v[piv]
                for c,a in row.items():
                    if c==piv: continue
                    nv=(v.get(c,0)-fac*a)%self.p
                    if nv:v[c]=nv
                    elif c in v:del v[c]
        return {self.freepos[i]:c for i,c in v.items() if i in self.freepos and c%self.p}
    def lift_free(self,qidx): return self.basis[self.free[qidx]]

class TargetedE:
    def __init__(self,j,k,p=P): self.j=j;self.k=k;self.p=p;self.cache={}
    def space(self,mu):
        mu=tuple(mu)
        if mu not in self.cache:self.cache[mu]=QuotSpace(self.j,self.k,mu,self.p)
        return self.cache[mu]
    def action_root(self,x,mu):
        src=self.space(mu); nu=wadd(mu,rootwt(x)); tgt=self.space(nu)
        # matrix tgt.dim x src.dim as list dict columns
        cols=[]
        for q in range(src.dim):
            b=src.lift_free(q); act=act_x_basis(x,b)
            mv={tgt.idx[z]:c for z,c in act.items() if z in tgt.idx}
            cols.append(tgt.reduce_vec(mv))
        return nu,tgt,cols
    def apply_root_vec(self,x,mu,vec):
        nu,tgt,cols=self.action_root(x,mu)
        out=defaultdict(int)
        for j,c0 in vec.items():
            for i,c in cols[j].items():out[i]=(out[i]+c0*c)%self.p
        return nu,{i:c for i,c in out.items() if c}

if __name__=='__main__':
    E=TargetedE(12,-20)
    tests=[(0,-4,-3,0,3,4),(-1,-4,-2,0,3,4)]
    for mu in tests:
        S=E.space(mu);print(mu,'Mdim',len(S.basis),'rels',len(S.relations),'Edim',S.dim)

def poly_action(E, mu, vec, poly, shap):
    # poly dict PBW word(tuple root indices in shap.roots order)-> rational/sympy coeff
    out_total=defaultdict(int); final_mu=None
    for word,coef in poly.items():
        num=int(coef.p) if hasattr(coef,'p') else int(coef.as_numer_denom()[0]) if hasattr(coef,'as_numer_denom') else int(coef)
        den=int(coef.q) if hasattr(coef,'q') else int(coef.as_numer_denom()[1]) if hasattr(coef,'as_numer_denom') else 1
        cc=(num*pow(den,-1,E.p))%E.p
        curmu=tuple(mu); cur=dict(vec)
        # product left-to-right acts rightmost first
        for z in reversed(word):
            curmu,cur=E.apply_root_vec(shap.roots[z],curmu,cur)
            if not cur: break
        if cur:
            if final_mu is None: final_mu=curmu
            elif curmu!=final_mu: raise ValueError('inconsistent final weight')
            for i,c in cur.items():out_total[i]=(out_total[i]+cc*c)%E.p
    return final_mu,{i:c for i,c in out_total.items() if c}
