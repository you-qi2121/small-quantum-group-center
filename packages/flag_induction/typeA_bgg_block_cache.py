#!/usr/bin/env python3
"""Versioned BGG cache builder with exact PBW block straightening.

The certified generic builder is imported without changing its file. Only
its bounded canonicalization backend is replaced. Every division is still
verified by exact rational multiplication; every edge is certified singular;
every complete diamond is certified using Verma-Hom uniqueness and PBW
leading terms, exactly as in typeA_bgg_general_cache.py.

For a negative type-A root vector x and a distinct root vector y,
ad_y^2(x)=0. Hence x*y^k=y^k*x+k*y^(k-1)*[x,y]. In the project's PBW order,
a nonzero bracket has greater root height than either input, so its root
index exceeds both. Repeated use of this identity inserts one generator
into an already sorted PBW word without traversing every adjacent swap.
"""

import argparse
from collections import OrderedDict, defaultdict
from pathlib import Path

import typeA_bgg_general_cache as generic


class BlockCanonical(generic.BoundedCanonical):
    def __init__(self, shapovalov, max_terms=50000, max_entries=2048,
                 max_single_terms=100000):
        super().__init__(shapovalov, max_terms, max_entries, max_single_terms)
        self.insertion_cache = OrderedDict()
        self.insertion_terms = 0
        self.insertion_maximum = 0
        self.insertion_hits = 0
        self.insertion_misses = 0
        self.brackets = {
            (x, y): self.shapovalov.bracket(x, y)
            for x in range(len(self.shapovalov.roots))
            for y in range(len(self.shapovalov.roots))
        }
        for (x, y), bracket in self.brackets.items():
            assert all(z > max(x, y) for z, _ in bracket)
            assert all(not self.brackets[y, z] for z, _ in bracket)

    def _retain_insertion(self, key, result):
        size = len(result)
        assert size <= self.max_single_terms, ('single PBW insertion exceeds resource bound', size)
        if size <= self.max_terms:
            while self.insertion_cache and (
                    self.insertion_terms + size > self.max_terms
                    or len(self.insertion_cache) >= self.max_entries):
                _, old = self.insertion_cache.popitem(last=False)
                self.insertion_terms -= len(old)
            self.insertion_cache[key] = result
            self.insertion_terms += size
            self.insertion_maximum = max(self.insertion_maximum, self.insertion_terms)
        return result

    def insert_left(self, x, word):
        """Return the canonical expansion of x times a sorted PBW word."""
        if not word or x <= word[0]:
            return {(x,) + word: 1}
        key = (x, word)
        if key in self.insertion_cache:
            self.insertion_hits += 1
            self.insertion_cache.move_to_end(key)
            return self.insertion_cache[key]
        self.insertion_misses += 1
        y = word[0]
        count = 1
        while count < len(word) and word[count] == y:
            count += 1
        prefix, tail = word[:count], word[count:]
        result = defaultdict(int)
        for monomial, coefficient in self.insert_left(x, tail).items():
            result[prefix + monomial] += coefficient
        for z, scalar in self.brackets[x, y]:
            for monomial, coefficient in self.insert_left(z, tail).items():
                result[prefix[:-1] + monomial] += count * scalar * coefficient
        result = {w: c for w, c in result.items() if c}
        return self._retain_insertion(key, result)

    def __call__(self, word):
        word = tuple(word)
        if all(a <= b for a, b in zip(word, word[1:])):
            return {word: 1}
        if word in self.cache:
            self.hits += 1
            self.cache.move_to_end(word)
            return self.cache[word]
        self.misses += 1
        # Retain the longest already sorted suffix, and insert only its prefix.
        split = len(word) - 1
        while split > 0 and word[split-1] <= word[split]:
            split -= 1
        result = {word[split:]: 1}
        for x in reversed(word[:split]):
            updated = defaultdict(int)
            for monomial, coefficient in result.items():
                for target, scalar in self.insert_left(x, monomial).items():
                    updated[target] += coefficient * scalar
            result = {w: c for w, c in updated.items() if c}
            assert len(result) <= self.max_single_terms, (
                'intermediate PBW polynomial exceeds resource bound', len(result))
        size = len(result)
        self.maximum_single_result = max(self.maximum_single_result, size)
        if size <= self.max_terms:
            while self.cache and (self.terms+size > self.max_terms
                                  or len(self.cache) >= self.max_entries):
                _, old = self.cache.popitem(last=False)
                self.terms -= len(old)
            self.cache[word] = result
            self.terms += size
            self.maximum_terms_seen = max(self.maximum_terms_seen, self.terms)
        return result

    def statistics(self):
        result = super().statistics()
        result.update({
            'backend': 'exact type-A generator insertion through equal-root blocks',
            'insertion_retained_term_bound': self.max_terms,
            'insertion_retained_entry_bound': self.max_entries,
            'insertion_maximum_retained_terms': self.insertion_maximum,
            'insertion_hits': self.insertion_hits,
            'insertion_misses': self.insertion_misses,
        })
        return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--highest-weight', required=True)
    parser.add_argument('--minimum-target-length', type=int, required=True)
    parser.add_argument('--cache', required=True, type=Path)
    parser.add_argument('--prime', type=int, default=1000003)
    parser.add_argument('--diamond-check', choices=['verma-leading', 'expanded'],
                        default='verma-leading')
    args = parser.parse_args()
    generic.BoundedCanonical = BlockCanonical
    highest = tuple(map(int, args.highest_weight.split(',')))
    generic.build(highest, args.minimum_target_length, args.cache,
                  args.prime, args.diamond_check)


if __name__ == '__main__':
    main()
