"""Sparse matrix evaluation of PBW operators on the D4 weight quotient."""
from functools import lru_cache
import numpy as np
from scipy.sparse import csr_matrix, coo_matrix
from d4_weight_bgg import BGGCalculation, WeightQuotient, encode
from sage.matrix.constructor import matrix
from sage.rings.integer_ring import ZZ

LIMIT = int(np.iinfo(np.int64).max)


def max_abs(a):
    if a.nnz == 0:
        return 0
    return max(abs(int(a.data.min())), abs(int(a.data.max())))


def product(a, b):
    # Each entry is a sum with at most one contribution per nonzero in its row of a.
    max_row = int(np.diff(a.indptr).max(initial=0))
    bound = max_abs(a) * max_abs(b) * max_row
    if bound > LIMIT:
        raise OverflowError('PBW matrix multiplication could exceed int64')
    return a @ b


class SparseCalculation(BGGCalculation):
    def differential(self, quotient, orbit, degree, edges, operators):
        if not hasattr(quotient, 'generator_matrix'):
            weights = {int(index): encode(weight)
                       for index, weight in quotient.factory.weight_dic.items()}

            @lru_cache(40)
            def generator_matrix(generator, source):
                target = source + weights[generator]
                source_basis, _ = quotient.basis(source)
                target_basis, lookup = quotient.basis(target)
                rows = []
                cols = []
                data = []
                for column, term in enumerate(source_basis):
                    for output, value in quotient.root_action(generator, term):
                        rows.append(lookup[output])
                        cols.append(column)
                        data.append(value)
                return coo_matrix((data,(rows,cols)),
                                  shape=(len(target_basis),len(source_basis)),
                                  dtype=np.int64).tocsr()
            quotient.generator_matrix = generator_matrix
            quotient.generator_weights = weights

        source = {}
        target = {}
        sizes = []
        for offsets, d in ((source,degree),(target,degree+1)):
            total = 0
            for w in self.bgg.column[d]:
                offsets[w] = total
                total += quotient.character[orbit[w]]
            sizes.append(total)

        entries = {}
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
                if term is None:
                    raise ValueError('A BGG edge cannot have an empty root word')
                if not term.nnz:
                    continue
                assert weight == orbit[t] and term.shape == shape
                assert max_abs(term)*abs(coefficient)+max_abs(combined) <= LIMIT
                combined = combined + coefficient*term
            coo = combined.tocoo()
            for i,j,c in zip(coo.row,coo.col,coo.data):
                if c:
                    entries[target[t]+int(i),source[s]+int(j)] = int(c)
        return matrix(ZZ,sizes[1],sizes[0],entries,sparse=True)


if __name__ == '__main__':
    import d4_weight_bgg
    d4_weight_bgg.BGGCalculation = SparseCalculation
    d4_weight_bgg.main()
