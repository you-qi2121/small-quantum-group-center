"""BGG computations for the B4 principal block."""
import json
import sys
from rank_four_bgg import resolution
import verify_b4 as b
import b4_differentials as d
import b4_filtered as filtered
from b4_factor_action import separated

# Index elements by w(2 rho). Record a reduced word in application order.
def reflect(i, x):
    y = list(x)
    if i == 3:
        y[i] *= -1
    else:
        y[i], y[i+1] = y[i+1], y[i]
    return tuple(y)

def compile_separated(_):
    # Use local factor caches per differential. Other types keep their own action.
    return filtered.compile_action(separated(d))


_resolution = resolution(b, d, reflect, compile_action=compile_separated)

def certify(row,col,weight,ch):
    if weight==b.ZERO and col==3 and 4<=row<=8:
        from b4_sparse import accelerated
        return filtered.certify(accelerated(_resolution),d,row,col,weight,ch,nested=True)
    invariant = {(5,2),(6,2),(7,2),(8,2),(9,2),(9,3),(10,3),(11,3),(12,3),(11,4),(12,4)}
    vector = {(a,3) for a in range(4,9)} | {(11,4)}
    if ((weight==b.ZERO and (row,col) in invariant) or
            (weight==b.VECTOR and (row,col) in vector)):
        from b4_sparse import accelerated
        return filtered.certify(accelerated(_resolution),d,row,col,weight,ch)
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
            [(r,3,False) for r in range(4,14)] + [(11,4,False),(12,4,False)])

def replay_jobs(saved, parallel_rows=()):
    """Partition checks by atlas position. Local runs replay every entry."""
    assert [(x['row'],x['column']) for x in saved] == [p[:2] for p in targets()]
    rows = set(parallel_rows)
    assert rows <= {6,7,8}
    return [(x,p) for x,p in zip(saved,targets()) if p[1]!=3 or p[0] not in rows]


def verify():
    saved = json.loads(FILE.read_text(encoding='utf-8'))
    assert len(saved) == len(targets())
    import os
    if os.environ.get('GITHUB_ACTIONS') == 'true' and sys.platform == 'linux':
        # Distribute the largest independent cells across the Linux runner.
        from concurrent.futures import ProcessPoolExecutor
        order = {(8,3):-10, (7,3):-9, (11,4):-8, (6,3):-7, (9,3):-6, (10,3):-5,
                 (5,3):-4, (12,4):-3, (11,3):-2, (4,3):-1,
                 (7,2):0, (6,2):1, (8,2):2, (12,3):3, (9,2):4, (5,2):5, (10,2):6}
        rows = os.environ.get('B4_PARALLEL_ROWS')
        assert rows in (None,'6,7,8')
        jobs = replay_jobs(saved, map(int,rows.split(',')) if rows else ())
        jobs.sort(key=lambda item:order.get(item[1][:2],3))
        with ProcessPoolExecutor(max_workers=4) as pool:
            pending = [(pool.submit(cell,*params),entry) for entry,params in jobs]
            for task,entry in pending:
                assert task.result() == entry
    else:
        for entry,params in zip(saved,targets()):
            assert cell(*params) == entry
    print('PASS B4 higher BGG matrices, integral compositions and ranks for this job.')

if __name__ == '__main__':
    if len(sys.argv)==3 and sys.argv[1]=='--verify-third':
        row=int(sys.argv[2])
        saved=json.loads(FILE.read_text(encoding='utf-8'))
        entry, = [x for x,p in replay_jobs(saved) if p[:2]==(row,3)]
        assert cell(row,3)==entry
        print(f'PASS independent replay of B4 ({row},3).')
    elif sys.argv[1:] == ['--write']:
        cells = [cell(*params) for params in targets()]
        FILE.write_text(json.dumps(cells,indent=2)+'\n',encoding='utf-8',newline='\n')
    else:
        assert not sys.argv[1:]
        verify()
