"""Sparse projection along the graph of the parabolic action."""
from bisect import bisect_left
from collections import Counter
from functools import cache

from bggcohomology.quantum_center import compute_phi
from sage.matrix.constructor import matrix
from sage.rings.integer_ring import ZZ


class DirectQuotient:
    def __init__(self, bgg, module):
        self.module = module
        self.phi = {
            int(index): tuple(tuple(map(int, term)) for term in terms)
            for index, terms in compute_phi(bgg).items()
        }
        self.components = {
            component[1][1]: index for index, component in enumerate(module.components)
        }

    @cache
    def reduce(self, symmetric, horizontal, vertical):
        for pos, generator in enumerate(horizontal):
            if generator in self.phi:
                break
        else:
            comp = self.components[len(horizontal)]
            return {symmetric + horizontal + vertical + (comp,): 1}

        horizontal_sign = (-1) ** (len(horizontal) - pos - 1)
        remaining_horizontal = horizontal[:pos] + horizontal[pos + 1:]
        result = Counter()
        for n, u, coeff in self.phi[generator]:
            npos = bisect_left(vertical, n)
            if npos < len(vertical) and vertical[npos] == n:
                continue
            upos = bisect_left(symmetric, u)
            vertical_sign = (-1) ** (len(vertical) - npos)
            remaining_symmetric = symmetric[:upos] + (u,) + symmetric[upos:]
            remaining_vertical = vertical[:npos] + (n,) + vertical[npos:]
            terms = self.reduce(remaining_symmetric, remaining_horizontal, remaining_vertical)
            for term, multiplicity in terms.items():
                result[term] -= horizontal_sign * vertical_sign * coeff * multiplicity
        return {term: value for term, value in result.items() if value}

    @cache
    def has_basis(self, weight):
        for key in self.module.weight_comp_index_numbers[weight]:
            component = self.module.components[key[-1]]
            start = component[0][1]
            end = start + component[1][1]
            if all(generator not in self.phi for generator in key[start:end]):
                return True
        return False

    def __contains__(self, weight):
        return weight in self.module.dimensions

    @cache
    def __getitem__(self, weight):
        module = self.module
        indices = module.weight_comp_index_numbers[weight]
        basis = []
        for key, col in indices.items():
            component = module.components[key[-1]]
            sym = component[0][1]
            end = sym + component[1][1]
            if all(generator not in self.phi for generator in key[sym:end]):
                basis.append(col)
        lookup = {col: row for row, col in enumerate(basis)}
        entries = {}
        for key, col in indices.items():
            component = module.components[key[-1]]
            sym = component[0][1]
            end = sym + component[1][1]
            terms = self.reduce(key[:sym], key[sym:end], key[end:-1])
            for term, value in terms.items():
                entries[lookup[indices[term]], col] = value
        self.reduce.cache_clear()
        return matrix(ZZ, len(basis), len(indices), entries, sparse=True)
