from itertools import permutations
from collections import Counter, defaultdict
m=6
roots=[]
for i in range(m):
  for j in range(i+1,m):
    v=[0]*m;v[i]=1;v[j]=-1;roots.append(tuple(v))
rho2=(5,3,1,-1,-3,-5)
theta=(1,0,0,0,0,-1)

def invlen(p): return sum(p[i]>p[j] for i in range(m) for j in range(i+1,m))
def permute(v,p):
 out=[0]*m
 for i in range(m): out[p[i]]=v[i]
 return tuple(out)
def dotsets(lam):
 vp=tuple(2*lam[i]+rho2[i] for i in range(m)); out=defaultdict(list)
 for p in permutations(range(m)):
  pv=permute(vp,p); d2=tuple(pv[i]-rho2[i] for i in range(m))
  out[invlen(p)].append(tuple(x//2 for x in d2))
 return out

def ext_counters(rs):
 ext=[Counter() for _ in range(len(rs)+1)];ext[0][(0,)*m]=1
 for r in rs:
  for k in range(len(rs)-1,-1,-1):
   for wt,c in list(ext[k].items()):
    nw=tuple(wt[i]+r[i] for i in range(m));ext[k+1][nw]+=c
 return ext
wu=ext_counters(roots); wn=ext_counters([tuple(-x for x in r) for r in roots])
# sym up to 2
sym=[Counter() for _ in range(3)];sym[0][(0,)*m]=1
for r in roots:
 new=[Counter() for _ in range(3)]
 for d in range(3):
  for wt,c in sym[d].items():
   for q in range(3-d):
    nw=tuple(wt[i]+q*r[i] for i in range(m));new[d+q][nw]+=c
 sym=new

def conv(A,B):
 C=Counter()
 for x,cx in A.items():
  for y,cy in B.items():
   C[tuple(x[i]+y[i] for i in range(m))]+=cx*cy
 return C
pair={}
for s in range(3): pair[s]=conv(sym[s],wu[2-s])

def Vchar(a):
 C=Counter()
 for s in range(3):
  if a+s<=15:
   C += conv(pair[s],wn[a+s])
 return C

dots=dotsets(theta)
for a in range(3,12):
 C=Vchar(a); dims=[]
 for ell in range(16):
  d=sum(C[t] for t in dots[ell]);dims.append(d)
 nz=[(i,d) for i,d in enumerate(dims) if d]
 chi=sum(((-1)**i)*d for i,d in nz)
 print('a',a,'target i',a-2,'nz',nz,'chi',chi)
