"""Use the derivation rule on symmetric, horizontal and vertical factors."""
from functools import lru_cache
from bisect import bisect_left
def separated(d):
    @lru_cache(65536)
    def sym(f,s):
        return [(a,c) for (a,b,z),c in d.root_action(f,(s,(),())).items()]
    @lru_cache(65536)
    def vert(f,v):
        return [(z,c) for (a,b,z),c in d.root_action(f,((),(),v)).items()]
    @lru_cache(65536)
    def hor(f,h):
        simple=[];extra=[]
        for (a,b,z),c in d.root_action(f,((),h,())).items():
            if not a:
                assert not z
                simple.append((b,c))
            else:
                assert len(a)==len(z)==1
                extra.append((b,a[0],z[0],c))
        return simple,extra
    @lru_cache(65536)
    def insert(s,k):
        i=bisect_left(s,k)
        return s[:i]+(k,)+s[i:]
    @lru_cache(65536)
    def wedge(v,k):
        i=bisect_left(v,k)
        if i<len(v) and v[i]==k:return None,0
        return v[:i]+(k,)+v[i:],(-1 if (len(v)-i)%2 else 1)
    def apply(f,x):
        z={}
        for (s,h,v),m in x.items():
            for a,c in sym(f,s):
                t=(a,h,v)
                z[t]=z.get(t,0)+m*c
            simple,extra=hor(f,h)
            for b,c in simple:
                t=(s,b,v)
                z[t]=z.get(t,0)+m*c
            for b,k,n,c in extra:
                w,e=wedge(v,n)
                if e:
                    t=(insert(s,k),b,w)
                    z[t]=z.get(t,0)+m*c*e
            for w,c in vert(f,v):
                t=(s,h,w)
                z[t]=z.get(t,0)+m*c
        return {t:c for t,c in z.items() if c}
    return apply
