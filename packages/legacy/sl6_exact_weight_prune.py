from itertools import permutations
from collections import Counter, defaultdict

m = 6
positive_roots = []
for i in range(m):
    for j in range(i+1, m):
        v = [0]*m
        v[i] = 1
        v[j] = -1
        positive_roots.append(tuple(v))

rho2 = (5,3,1,-1,-3,-5)  # 2 rho in e_i coordinates

candidates = {
    "theta": (1,0,0,0,0,-1),
    "omega2+omega4": (1,1,0,0,-1,-1),
    "2omega3": (1,1,1,-1,-1,-1),
}

def invlen(p):
    return sum(1 for i in range(m) for j in range(i+1,m) if p[i] > p[j])

def permute_vec(v,p):
    out=[0]*m
    for i in range(m):
        out[p[i]]=v[i]
    return tuple(out)

def dotsets(lam):
    lam2=tuple(2*x for x in lam)
    vp=tuple(lam2[i]+rho2[i] for i in range(m))
    out=defaultdict(set)
    for p in permutations(range(m)):
        pv=permute_vec(vp,p)
        d2=tuple(pv[i]-rho2[i] for i in range(m))
        assert all(x % 2 == 0 for x in d2)
        out[invlen(p)].add(tuple(x//2 for x in d2))
    return out

# Exterior powers of u and n, by weight support.
def exterior_counters(roots):
    ext=[Counter() for _ in range(len(roots)+1)]
    ext[0][(0,)*m]=1
    for r in roots:
        for k in range(len(roots)-1,-1,-1):
            for wt,c in list(ext[k].items()):
                nw=tuple(wt[i]+r[i] for i in range(m))
                ext[k+1][nw]+=c
    return ext

wedge_u=exterior_counters(positive_roots)
wedge_n=exterior_counters([tuple(-x for x in r) for r in positive_roots])

# Symmetric powers of u needed in the half triangle: b <= 7.
max_b=7
sym=[Counter() for _ in range(max_b+1)]
sym[0][(0,)*m]=1
for r in positive_roots:
    new=[Counter() for _ in range(max_b+1)]
    for d in range(max_b+1):
        for wt,c in sym[d].items():
            for q in range(max_b-d+1):
                nw=tuple(wt[i]+q*r[i] for i in range(m))
                new[d+q][nw]+=c
    sym=new

pair_support={}
for b in range(1,max_b+1):
    for s in range(b+1):
        st=set()
        for x in sym[s]:
            for y in wedge_u[b-s]:
                st.add(tuple(x[i]+y[i] for i in range(m)))
        pair_support[(s,b-s)]=st

wedge_n_support=[set(c) for c in wedge_n]

def target_occurs(a,b,target):
    # Cor. 2.18 specialized to j=a+b, k=-2a:
    # V_{a+b,-2a} = direct sum_{s=0}^b Sym^s(u) tensor
    #                  Lambda^{b-s}(u) tensor Lambda^{a+s}(n)
    for s in range(b+1):
        if a+s > 15:
            continue
        P=pair_support[(s,b-s)]
        Z=wedge_n_support[a+s]
        if len(P) <= len(Z):
            for p in P:
                need=tuple(target[i]-p[i] for i in range(m))
                if need in Z:
                    return True
        else:
            for z in Z:
                need=tuple(target[i]-z[i] for i in range(m))
                if need in P:
                    return True
    return False

for name,lam in candidates.items():
    dots=dotsets(lam)
    print(name)
    for b in range(1,8):
        row=[]
        for a in range(b+1,16-b):  # b<a and a+b<=15
            ell=a-b
            hits=sum(target_occurs(a,b,t) for t in dots[ell])
            row.append((a,hits))
        print(" b=%d:" % b, row)
    print()
