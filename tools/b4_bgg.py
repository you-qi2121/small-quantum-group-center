"""BGG computations for the B4 principal block."""
import json
import sys
from rank_four_bgg import resolution
import verify_b4 as b
import b4_differentials as d
from b4_filtered import compile_action, filtered_ranks

# Index elements by w(2 rho). Record a reduced word in application order.
def reflect(i, x):
    y = list(x)
    if i == 3:
        y[i] *= -1
    else:
        y[i], y[i+1] = y[i+1], y[i]
    return tuple(y)

_resolution = resolution(b, d, reflect, compile_action=compile_action)

def certify(row,col,weight,ch):
    # The diagonal incoming ranks here must attain the independently
    # computed ranks from the negative Hochschild degree recurrence.
    invariant = {(5,2),(6,2),(7,2),(8,2),(9,2),(9,3),(10,3),(11,3),(12,3),(11,4),(12,4)}
    vector = {(8,3),(11,4)}
    if ((weight==b.ZERO and (row,col) in invariant) or
            (weight==b.VECTOR and (row,col) in vector)):
        result = _resolution.certify(row,col,weight,ch,filtered=filtered_ranks)
        dims = [0]*(row-col)
        for x,m in ch.items():
            mu,i = b.dominant(x)
            if mu==weight and i<row-col:
                dims[i] += m
        incoming = 0
        for size in dims:
            incoming = size-incoming
            assert incoming>=0
        assert result['ranks'][0]==incoming
        return result
    adaptive = col>=3
    sample = 1 if col==2 and row==4 and weight==b.ZERO else None
    return _resolution.certify(row,col,weight,ch,adaptive,sample)


def cell(row,col,partial=False):
    ch = b.character(row,col)
    weights = sorted({b.dominant(w)[0] for w in ch if b.dominant(w)[1]==row-col})
    if partial:
        weights.remove(b.ZERO)
    records = [certify(row,col,w,ch) for w in weights]
    dim = sum(r['multiplicity']*r['dimension'] for r in records)
    print('B4',row,col,dim,[(r['weight'],r['ranks'],r['multiplicity']) for r in records],flush=True)
    return dict(row=row,column=col,dimension=None if partial else dim,weights=records)


FILE = b.RECEIPT.with_name('higher-bgg.json')

def targets():
    # (2,1) is an independent overlap with the low-degree verifier.
    return ([(r,1,False) for r in range(2,16)] +
            [(r,2,False) for r in range(4,15)] +
            [(r,3,r==8) for r in range(8,14)] + [(11,4,False),(12,4,False)])

def verify():
    saved = json.loads(FILE.read_text(encoding='utf-8'))
    assert len(saved) == len(targets())
    import os
    if os.environ.get('GITHUB_ACTIONS') == 'true' and sys.platform == 'linux':
        # Distribute the largest independent cells across the Linux runner.
        from concurrent.futures import ProcessPoolExecutor
        order = {(11,4):-6, (9,3):-5, (10,3):-4, (12,4):-3, (8,3):-2, (11,3):-1,
                 (7,2):0, (6,2):1, (8,2):2, (12,3):3, (9,2):4, (5,2):5, (10,2):6}
        jobs = sorted(zip(saved,targets()),key=lambda item:order.get(item[1][:2],3))
        with ProcessPoolExecutor(max_workers=4) as pool:
            pending = [(pool.submit(cell,*params),entry) for entry,params in jobs]
            for task,entry in pending:
                assert task.result() == entry
    else:
        for entry,params in zip(saved,targets()):
            assert cell(*params) == entry
    print('PASS B4 higher BGG matrices, integral compositions and rational ranks.')

if __name__ == '__main__':
    if sys.argv[1:] == ['--write']:
        cells = [cell(*params) for params in targets()]
        FILE.write_text(json.dumps(cells,indent=2)+'\n',encoding='utf-8',newline='\n')
    else:
        assert not sys.argv[1:]
        verify()
