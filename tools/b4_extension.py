"""B4 Cartan tables and differential replays in columns four through seven."""
from pathlib import Path
import json
import os
import sys

import b4_bgg as g
from b4_cartan import vector
from c4_cartan import cell as invariant

DATA = Path(__file__).resolve().parents[1] / 'data/verification/b4'
MIDPOINTS = [(10,6),(9,6),(9,7),(8,7)]
POSITIONS = [(r,4) for r in range(4,11)] + [(10,5),(11,5)] + MIDPOINTS
CHECK_VECTOR = {(10,4),(11,5)}
ZERO, VECTOR = g.b.ZERO, g.b.VECTOR


def load(name):
    return json.loads((DATA / name).read_text(encoding='utf8'))


def tables():
    answer = []
    for w in (ZERO,VECTOR):
        table = [[None]*(r+1) for r in range(17)]
        for c in range(9):
            for r in range(c,17-c):
                degree = 16-r+c
                if w == ZERO:
                    m = invariant(r,c)['multiplicity']
                else:
                    # The numerator is generated in degree four. Check all
                    # bidegrees in degree eleven, then use multiplication.
                    m = vector(r,c) if degree<=11 else 0
                    if degree==11:
                        assert m==0
                assert m>=0
                for i,j in {(r,c),(16-c,16-r)}:
                    assert table[i][j] is None
                    table[i][j]=m
                if c:
                    assert m>=table[r-1][c-1]
        assert all(type(x) is int for row in table for x in row)
        answer.append(dict(weight=list(w),dimension=g.b.dimension(w),
                           multiplicity=sum(map(sum,table)),table=table))
    return answer


def excluded(pos):
    if pos in CHECK_VECTOR:
        return {ZERO}
    if pos[1]==7:
        # The adjoint bound is exhausted in degrees 5,6,7. The 44,
        # 84 and 126 vanish in every degree of this table.
        return {ZERO, VECTOR, g.b.ADJOINT, (2,2,2,2), (1,2,3,3), (1,2,3,4)}
    return {ZERO,VECTOR}


def replay(pos):
    r,c=pos
    import b4_sparse
    if pos in MIDPOINTS:
        from b4_incoming import characters
        ch=next(z for i,j,z in characters() if (i,j)==pos)
    else:
        ch=g.b.character(r,c)
    engine=b4_sparse.accelerated(g._resolution)
    wanted=sorted({g.b.dominant(x)[0] for x in ch if g.b.dominant(x)[1]==r-c})
    saved=next(t for t in load('additional-bgg.json') if (t['row'],t['column'])==pos)
    omit=excluded(pos)
    assert [list(w) for w in wanted if w not in omit]==[t['weight'] for t in saved['weights']]
    # Factoring the root action does not change the order of monomials.
    for rec in sorted(saved['weights'],key=lambda t:t['chain_dimensions'][1]):
        w=tuple(rec['weight'])
        if pos in MIDPOINTS:
            value=b4_sparse.certify(r,c,w,ch)
        elif pos not in CHECK_VECTOR or w in (VECTOR,g.b.ADJOINT):
            value=g.filtered.certify(engine,g.d,r,c,w,ch,
                                     nested=pos not in CHECK_VECTOR or w==VECTOR)
        else:
            value=g.certify(r,c,w,ch)
        assert value==rec,(r,c,w)
        g.d.root_action.cache_clear()
    print('PASS B4',pos,len(saved['weights']),'additional weights',flush=True)


def verify():
    import b4_adjoint
    b4_adjoint.verify()
    import b4_exterior
    b4_exterior.verify()
    assert tables()==load('cartan-multiplicities.json')
    print('PASS B4 trivial and vector multiplicities on all 153 cells.',flush=True)
    if os.environ.get('GITHUB_ACTIONS')=='true' and sys.platform=='linux':
        from concurrent.futures import ProcessPoolExecutor
        # Only one large midpoint per worker. Schedule it alongside
        # smaller rational replays to limit simultaneous matrix storage.
        with ProcessPoolExecutor(max_workers=3) as pool:
            large=MIDPOINTS
            ordinary=[p for p in reversed(POSITIONS) if p not in MIDPOINTS]
            # Serialize the very large checks but run the others concurrently.
            checks=[pool.submit(replay,large[0])]
            others=[pool.submit(replay,pos) for pos in ordinary]
            for pos in large[1:]:
                checks[-1].result()
                checks.append(pool.submit(replay,pos))
            for task in checks+others:
                task.result()
    else:
        for pos in POSITIONS:
            replay(pos)


def include(result,profiles,lower):
    """Validate completeness, the two Cartan tables and all overlaps."""
    from collections import Counter
    # Already achieved by earlier differential ranks and reflection.
    attained=Counter()
    for (r,c,w),m in lower.items():
        if w==g.b.ADJOINT:
            attained[16-r+c]+=m
        if w in {(2,2,2,2),(1,2,3,3),(1,2,3,4)}:
            assert m==0
    assert attained==Counter({5:2,6:12,7:12})
    records=load('cartan-multiplicities.json')
    assert [t['weight'] for t in records]==[list(ZERO),list(VECTOR)]
    assert [t['multiplicity'] for t in records]==[6561,625]
    old=result['table']
    for data in records:
        w=tuple(data['weight'])
        table=data['table']
        assert [len(row) for row in table]==list(range(1,18))
        assert data['dimension']==g.b.dimension(w)
        assert sum(map(sum,table))==data['multiplicity']
        for r,row in enumerate(table):
            for c,m in enumerate(row):
                assert m==table[16-c][16-r] and 0<=m
                if c and r+c<=16:
                    assert m>=table[r-1][c-1]
                bound=lower.get((r,c,w),0)
                assert bound<=m
                if old[r][c] is not None:
                    assert bound==m
                if m:
                    lower[r,c,w]=m
        for p in profiles:
            m=table[p['row']][p['column']]
            entry=next((x for x in p['weights'] if tuple(x['weight'])==w),None)
            assert (entry['lower']<=m<=entry['upper']) if entry else m==0
    saved=load('additional-bgg.json')
    assert [(x['row'],x['column']) for x in saved]==POSITIONS
    for row in saved:
        r,c=row['row'],row['column']
        ref=next(p for p in profiles if (p['row'],p['column'])==(r,c))
        omit=excluded((r,c))
        expected=[x for x in ref['weights'] if tuple(x['weight']) not in omit]
        assert [x['weight'] for x in expected]==[x['weight'] for x in row['weights']]
        for x,y in zip(row['weights'],expected):
            w=tuple(x['weight'])
            assert x['dimension']==g.b.dimension(w)
            assert x['chain_dimensions']==([0]+y['chain_dimensions'])[-3:]
            a,n,b=x['chain_dimensions']
            u,v=x['ranks']
            assert u==y['incoming_rank'] and 0<=u<=min(a,n) and 0<=v<=min(n,b)
            assert n-u-v==x['multiplicity']==lower.get((r,c,w),0)
            if (r,c) in MIDPOINTS:
                assert x['multiplicity']==0 and v==n-u
                continue
            assert len(x['matrix_sha256'])==2 and all(len(h)==64 and int(h,16)>0 for h in x['matrix_sha256'])
        parts=[dict(weight=t['weight'],dimension=t['dimension'],multiplicity=t['table'][r][c])
               for t in records if t['table'][r][c]]
        assert all(tuple(x['weight'])==VECTOR or x['multiplicity']==0 for x in row['weights'])
        total=sum(x['dimension']*x['multiplicity'] for x in parts)
        for i,j in {(r,c),(16-c,16-r)}:
            assert old[i][j] is None
            old[i][j]=total
        result['exact_interior_cells'].append(dict(row=r,column=c,dimension=total,constituents=parts))
    # Lefschetz injection up to each midpoint rules out further weights
    # below it. On the diagonal use Lachowska-Qi II, Theorem 3.6.
    transfers=[]
    sources={}
    for a,b in MIDPOINTS:
        positions=[]
        for k in range(1,b-4):
            r,c=a-k,b-k
            sources[r,c]=(a,b)
            positions.extend([[r,c],[16-c,16-r]])
        transfers.append(dict(source=[a,b],positions=positions))
    for r,c in [(a,a) for a in range(5,9)]+list(sources):
        if r==c:
            assert records[0]['table'][r][c]==1
        else:
            a,b=sources[r,c]
            assert records[0]['table'][r][c]==old[a][b]
        assert records[1]['table'][r][c]==0
        m=records[0]['table'][r][c]
        for i,j in {(r,c),(16-c,16-r)}:
            assert old[i][j] is None
            old[i][j]=m
        result['exact_interior_cells'].append(dict(row=r,column=c,dimension=m,
            constituents=[dict(weight=list(ZERO),multiplicity=m,dimension=1)]))
    result['diagonal_theorem']='Lachowska-Qi II, Theorem 3.6'
    result['lefschetz_sources']=transfers
    result['exterior_power_vanishing']=[3,4]
    assert all(x is not None for row in old for x in row)
    result['cartan_certificate']='cartan-multiplicities.json'
    result['additional_certificate']='additional-bgg.json'
    result['invariant_dimension']=records[0]['multiplicity']
    result['vector_multiplicity']=records[1]['multiplicity']
    result['adjoint_multiplicity']=sum(attained.values())
    result['traceless_symmetric_square_multiplicity']=0
    assert all(old[k][k]==1 for k in range(17))


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Run with assertions enabled.')
    if len(sys.argv)==3:
        pos=tuple(map(int,sys.argv[1:]))
        assert pos in POSITIONS
        replay(pos)
    elif not sys.argv[1:]:
        verify()
    else:
        raise SystemExit('Usage: python tools/b4_extension.py [ROW COLUMN]')
