"""B4 full character scan and incoming ranks via negative Hochschild vanishing."""
from collections import Counter, defaultdict
from math import comb
from struct import iter_unpack
import json
import sys
import verify_b4 as b

FILE = b.RECEIPT.with_name('incoming-ranks.json')
# One base-2^64 digit per Euclidean weight, offset by 16 in each
# coordinate. Positive degree is at most 8. At most 7 distinct positive
# roots can contribute to any coordinate of the exterior negative part.
def index(w):
    return sum(c*32**k for k,c in enumerate(w))

def translate(series, root):
    step = 64*index(root)
    return series<<step if step>0 else series>>(-step)

def characters():
    n = b.N
    # Coefficient of u^c t^h in the positive symmetric/exterior product.
    coeff = [[0]*(c+1) for c in range(n//2+1)]
    coeff[0][0] = 1<<(64*index((16,)*4))
    for root in b.roots():
        for c in range(n//2,0,-1):
            for h,x in enumerate(coeff[c-1]):
                coeff[c][h+1] += translate(x,root)
        for c in range(1,n//2+1):
            for h,x in enumerate(coeff[c-1]):
                coeff[c][h] += translate(x,root)
    for c in range(1,n//2+1):
        # Even the sum over all exterior degrees fits in one digit.
        assert (1<<n)*sum(comb(n+c-h-1,c-h)*comb(n,h) for h in range(c+1)) < 1<<64
        series = coeff[c]+[0]*(n-c)
        for root in b.roots():
            for j in range(n,0,-1):
                series[j] += translate(series[j-1],b.negative(root))
        for a in range(c,n-c+1):
            j = a+c
            x = series[j]
            raw = x.to_bytes(8*((x.bit_length()+63)//64),'little')
            ch = Counter({tuple(((k>>(5*i))&31)-16 for i in range(4)):m
                          for k,(m,) in enumerate(iter_unpack('<Q',raw)) if m})
            assert sum(ch.values())==sum(comb(n+c-h-1,c-h)*comb(n,h)*comb(n,j-h)
                                         for h in range(c+1))
            yield a,c,ch

def profile():
    for a,c,ch in characters():
        i = a-c
        groups = defaultdict(lambda:[0]*(i+2))
        for wt,m in ch.items():
            w,k = b.dominant(wt)
            if k is not None and k<=i+1:
                groups[w][k] += m
        entries = []
        for w,dims in sorted(groups.items()):
            rank = 0
            for size in dims[:i]:
                rank = size-rank
                assert rank>=0
            assert 0<=rank<=dims[i]
            if dims[i]:
                assert ([0]+dims)[-3:]==b.chain_dimensions(ch,a,c,w)
                upper = dims[i]-rank
                lower = max(0,upper-dims[i+1])
                entries.append(dict(weight=list(w),chain_dimensions=dims,
                                    incoming_rank=rank,lower=lower,upper=upper))
        yield dict(row=a,column=c,weights=entries)

def verify():
    data = list(profile())
    assert len(data)==64
    assert data==json.loads(FILE.read_text(encoding='utf8'))
    print('PASS B4 incoming ranks on 64 half-table interior positions.')
    return data

if __name__=='__main__':
    if sys.argv[1:]==['--write']:
        results = list(profile())
        FILE.write_text(json.dumps(results,indent=2)+'\n',encoding='utf8',newline='\n')
    else:
        assert not sys.argv[1:]
        verify()
