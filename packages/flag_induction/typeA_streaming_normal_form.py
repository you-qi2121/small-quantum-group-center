"""Memory-bounded action backend for the unchanged integral normal form.

Basis order and integer action formulas are inherited unchanged from
typeA_normal_form.py. Only memoization changes: weight spaces use an LRU
budget, and applying a root to a sparse vector computes only the needed
basis-vector actions. No complete root-action block is retained.
"""

from collections import OrderedDict,defaultdict
from functools import lru_cache

from typeA_normal_form import NormalFormE,add_weight


class StreamingNormalFormE(NormalFormE):
    def __init__(self,n,a,b,p=None,max_cached_basis=250000,
                 max_weight_spaces=256,max_cached_actions=20000):
        super().__init__(n,a,b,p)
        self.cache=OrderedDict()
        self.max_cached_basis=max_cached_basis
        self.max_weight_spaces=max_weight_spaces
        self.cached_basis_count=0
        self.maximum_cached_basis=0
        self.weight_space_hits=0;self.weight_space_misses=0
        self.weight_space_evictions=0
        self._bounded_action=lru_cache(maxsize=max_cached_actions)(
            lambda x,basis:NormalFormE.action_basis.__wrapped__(self,x,basis))

    def space(self,mu):
        mu=tuple(mu)
        if mu in self.cache:
            self.weight_space_hits+=1;self.cache.move_to_end(mu)
            return self.cache[mu]
        self.weight_space_misses+=1
        value=super().space(mu)
        self.cached_basis_count+=value.dim
        while len(self.cache)>1 and (self.cached_basis_count>self.max_cached_basis
                                    or len(self.cache)>self.max_weight_spaces):
            key,old=self.cache.popitem(last=False)
            assert key!=mu
            self.cached_basis_count-=old.dim
            self.weight_space_evictions+=1
        self.maximum_cached_basis=max(self.maximum_cached_basis,self.cached_basis_count)
        return value

    def action_basis(self,x,basis):
        return self._bounded_action(tuple(x),basis)

    def apply_root_vec(self,x,mu,vec):
        x=tuple(x);mu=tuple(mu)
        src=self.space(mu)
        nu=add_weight(mu,self.root_weight(x));tgt=self.space(nu)
        out=defaultdict(int)
        for j,scalar in vec.items():
            for basis,c in self.action_basis(x,src.basis[j]).items():
                out[tgt.idx[basis]]+=scalar*c
        if self.p is None:
            return nu,{j:c for j,c in out.items() if c}
        return nu,{j:c%self.p for j,c in out.items() if c%self.p}

    def statistics(self):
        action=self._bounded_action.cache_info()
        return {'basis_cache_budget':self.max_cached_basis,
                'weight_space_cache_budget':self.max_weight_spaces,
                'maximum_cached_basis_vectors':self.maximum_cached_basis,
                'weight_space_cache_hits':self.weight_space_hits,
                'weight_space_cache_misses':self.weight_space_misses,
                'weight_space_cache_evictions':self.weight_space_evictions,
                'basis_action_cache_hits':action.hits,
                'basis_action_cache_misses':action.misses,
                'basis_action_cache_size':action.currsize,
                'basis_action_cache_budget':action.maxsize}
