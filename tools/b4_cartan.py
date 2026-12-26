"""Multiplicity of the standard SO(9) representation by signed walls."""
from collections import defaultdict
from itertools import product
from math import comb
from c4_cartan import COORDS, Echelon, add, compositions, wall_rows


def monomials(a,b,h,source):
    # h records the parity of the scalar monomial, before twisting by V^T.
    for x,y in product(compositions(a),compositions(b)):
        mismatches=[i for i in COORDS if (x[i]+y[i]+(i>=4-h))%2]
        if len(mismatches)!=int(source):
            continue
        k=mismatches[0] if source else -1
        if all(i==k or x[i]+y[i] for i in COORDS):
            yield x,y,k


def block(a,b,h):
    target=set(monomials(a,b,h,False))
    rank=Echelon()
    contractions=defaultdict(dict)
    n=0
    for axis in (0,1):
        source={m:i for i,m in enumerate(monomials(a-1+axis,b-axis,h,True),n)}
        n+=len(source)
        for row in sorted(wall_rows(source),key=len):
            rank.insert(row)
        for (x,y,k),t in source.items():
            xx,yy=list(x),list(y)
            (xx,yy)[axis][k]+=1
            key=tuple(xx),tuple(yy),-1
            assert key in target
            add(contractions[key],t,1)
    walls=rank.rank()
    for row in contractions.values():
        rank.insert(row)
    m=len(target)-rank.rank()+walls
    assert 0<=m<=len(target)
    return dict(negative=h,target=len(target),source=n,wall_rank=walls,
                augmented_rank=rank.rank(),multiplicity=m)


def vector(row,column):
    a,b=16-row,column
    return sum(comb(4,h)*block(a,b,h)['multiplicity'] for h in range((a+b)%2,5,2))
