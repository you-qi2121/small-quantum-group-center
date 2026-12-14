"""Compute a certified modular rank lower bound from the D4 symmetry blocks."""
import argparse
import json
import os
import sys
from pathlib import Path

from scipy.sparse import load_npz
from compact_bgg import rank
from d4_weight_bgg import known_bounds

HERE=Path(__file__).parent


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('repo',type=Path)
    parser.add_argument('cells',nargs='+')
    parser.add_argument('--binary',type=Path,required=True)
    parser.add_argument('--prime',type=int,default=127)
    args=parser.parse_args()
    sys.path.insert(0,str(args.repo/'tools'))
    from verify_d4_f4_edges import d4_receipt_chains
    for coordinates in args.cells:
        row,col=map(int,coordinates.split(','))
        prefix=HERE/f'd4-{row}{col}-{args.prime}'
        records=json.loads(Path(f'{prefix}-sectors.json').read_text())
        actual_in=out=0
        dimensions = d4_receipt_chains(row,col,from_degree_zero=True)[(0,)*4]
        total_ex = 0
        for size in dimensions[:-2]:
            total_ex = size-total_ex
            assert total_ex >= 0
        assert sum(r['chains'][1]*r['mult'] for r in records)==dimensions[-2]
        previous_nullity=0
        for i,r in enumerate(records):
            name=r['sector']
            source=load_npz(f'{prefix}-{name}-in.npz')
            target=load_npz(f'{prefix}-{name}-out.npz')
            print('RANKING',coordinates,name,source.shape,target.shape,flush=True)
            os.environ.pop('BGG_INCOMING_TARGET',None)
            m,pivot=rank(source,args.binary,args.prime,'rows')
            actual_in+=r['mult']*m
            pivot_set=set(pivot)
            target=target[:,[j for j in range(target.shape[1]) if j not in pivot_set]]
            # At the last block a proven lower bound can cap the needed outgoing rank.
            cap=target.shape[1]
            if i==len(records)-1 and actual_in==total_ex:
                lower=known_bounds(args.repo,row,col)[(0,)*4]
                cap-=max(0,(lower-previous_nullity+r['mult']-1)//r['mult'])
            os.environ['BGG_MODULAR_TARGET']=str(cap)
            n,_=rank(target,args.binary,args.prime)
            out+=r['mult']*n
            previous_nullity+=r['mult']*(target.shape[1]-n)
            r.update(incoming_mod=m,outgoing_mod=n)
            print('SECTOR RESULT',coordinates,r,flush=True)
        assert actual_in<=total_ex
        d=dimensions[-2]
        upper=d-total_ex-out
        lower=known_bounds(args.repo,row,col)[(0,)*4]
        assert upper>=lower
        method=f'modular {"equality" if upper==lower else "upper bound"} at {args.prime}'
        print(json.dumps({'type':'D4','r':row,'c':col,'dimension':upper,'lower':lower,
                          'constituents':[((0,)*4,upper)],
                          'ranks':[((0,)*4,d,(total_ex,out),method)],
                          'without_invariants':False,'sectors':records}),flush=True)


if __name__=='__main__':
    main()
