"""Modular BGG bounds using SciPy CSR blocks throughout."""
import argparse
from functools import lru_cache
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile

import numpy as np
from scipy.sparse import bmat, coo_matrix, csr_matrix, load_npz, save_npz
from d4_weight_bgg import BGGCalculation, WeightQuotient, encode, known_bounds
from d4_sparse_bgg import product


class CompactCalculation(BGGCalculation):
    def differential(self, quotient, orbit, degree, edges, operators):
        if not hasattr(quotient, 'generator_matrix'):
            wts = {int(index): encode(weight)
                   for index,weight in quotient.factory.weight_dic.items()}
            quotient.basis = lru_cache(12)(quotient.basis.__wrapped__)
            quotient.root_action = lru_cache(10000)(quotient.root_action.__wrapped__)

            @lru_cache(12)
            def generator_matrix(generator, source):
                basis, _ = quotient.basis(source)
                target, lookup = quotient.basis(source+wts[generator])
                rows,cols,values = [],[],[]
                for index,term in enumerate(basis):
                    for output,value in quotient.root_action(generator,term):
                        rows.append(lookup[output])
                        cols.append(index)
                        values.append(value)
                return coo_matrix((values,(rows,cols)),shape=(len(target),len(basis)),
                                  dtype=np.int64).tocsr()

            quotient.generator_matrix = generator_matrix
            quotient.generator_weights = wts
        sources = [v for v in self.bgg.column[degree] if quotient.character[orbit[v]]]
        targets = [v for v in self.bgg.column[degree+1] if quotient.character[orbit[v]]]
        if degree == -1:
            sources = []
        blocks = {}
        for s,t in edges:
            shape = (quotient.character[orbit[t]],quotient.character[orbit[s]])
            combined = csr_matrix(shape,dtype=np.int64)
            for sequence, coefficient in operators[s,t]:
                weight = orbit[s]
                term = None
                for generator in sequence:
                    factor = quotient.generator_matrix(generator,weight)
                    term = factor if term is None else product(factor,term)
                    weight += quotient.generator_weights[generator]
                    if not term.nnz:
                        break
                if term is not None and term.nnz:
                    assert weight == orbit[t] and term.shape == shape
                    max_abs = lambda a: int(np.abs(a.data).max(initial=0))
                    assert abs(coefficient)*max_abs(term)+max_abs(combined) <= np.iinfo(np.int64).max
                    combined = combined + coefficient*term
            blocks[t,s] = combined
        if not sources or not targets:
            return csr_matrix((sum(quotient.character[orbit[v]] for v in targets),
                               sum(quotient.character[orbit[v]] for v in sources)),dtype=np.int64)
        empty = {}
        for t in targets:
            for s in sources:
                shape = (quotient.character[orbit[t]],quotient.character[orbit[s]])
                empty[t,s] = csr_matrix(shape,dtype=np.int64)
        return bmat([[blocks.get((t,s),empty[t,s]) for s in sources] for t in targets],format='csr')


def rank(matrix, binary, prime, mode='rank'):
    if matrix.nnz == 0:
        return 0,()
    with tempfile.TemporaryFile() as entries:
        nr,nc = matrix.shape
        entries.write(f'{nr} {nc} {matrix.nnz}\n'.encode())
        for i in range(nr):
            start,end = matrix.indptr[i:i+2]
            entries.write(''.join(f'{i} {j} {x % prime}\n' for j,x in
                                  zip(matrix.indices[start:end],matrix.data[start:end])).encode())
        entries.seek(0)
        output = subprocess.check_output([str(binary),str(prime),mode],stdin=entries)
    value,*pivots = map(int,output.split())
    if mode=='rows':
        assert len(set(pivots))==len(pivots)==value
    return value,pivots


def main():
    p = argparse.ArgumentParser()
    p.add_argument('repo',type=Path)
    p.add_argument('cells',nargs='+')
    p.add_argument('--prime',type=int,default=1000003)
    p.add_argument('--binary',type=Path)
    p.add_argument('--reuse-matrices',action='store_true')
    p.add_argument('--assemble-only',action='store_true')
    args = p.parse_args()
    if not args.assemble_only and args.binary is None:
        p.error("--binary is required for rank calculations")
    calc = None
    highest = (0,)*4
    sys.path.insert(0,str(args.repo/'tools'))
    from verify_d4_f4_edges import d4_receipt_chains
    for cell in args.cells:
        row,column = map(int,cell.split(','))
        i,j,k = row-column,row+column,-2*row
        path_in = Path(__file__).with_name(f'd4-{row}{column}-incoming.npz')
        path_out = Path(__file__).with_name(f'd4-{row}{column}-outgoing.npz')
        if args.reuse_matrices and path_in.exists() and path_out.exists():
            incoming,outgoing = load_npz(path_in),load_npz(path_out)
        else:
            calc = calc or CompactCalculation()
            q = WeightQuotient(calc.bgg,j,k)
            print('BUILD',row,column,flush=True)
            _, incoming, outgoing = calc.component_differentials(q,highest,i)
            q.basis.cache_clear()
            q.root_action.cache_clear()
            q.generator_matrix.cache_clear()
            del q
            save_npz(path_in,incoming)
            save_npz(path_out,outgoing)
        print('MATRICES',incoming.shape,incoming.nnz,outgoing.shape,outgoing.nnz,flush=True)
        if args.assemble_only:
            continue
        dimensions = d4_receipt_chains(row,column,from_degree_zero=True)[highest]
        exact = 0
        for size in dimensions[:-2]:
            exact = size-exact
            assert exact >= 0
        prev,d,following = dimensions[-3:]
        assert incoming.shape == (d,prev) and outgoing.shape == (following,d)
        os.environ['BGG_INCOMING_TARGET'] = str(exact)
        actual,pivots = rank(incoming,args.binary,args.prime,'rows')
        assert exact == actual
        pivot_set = set(pivots)
        del incoming
        outgoing = outgoing[:,[x for x in range(d) if x not in pivot_set]]
        lower = known_bounds(args.repo,row,column)[highest]
        os.environ['BGG_MODULAR_TARGET'] = str(d-exact-lower)
        mod,_ = rank(outgoing,args.binary,args.prime)
        upper = d-exact-mod
        assert upper>=lower
        method = f'modular {"equality" if upper==lower else "upper bound"} at {args.prime}'
        print(json.dumps({'type':'D4','r':row,'c':column,'dimension':upper,
                          'constituents':[(highest,upper)],'ranks':[(highest,d,(exact,mod),method)],
                          'without_invariants':False}),flush=True)


if __name__=='__main__':
    main()
