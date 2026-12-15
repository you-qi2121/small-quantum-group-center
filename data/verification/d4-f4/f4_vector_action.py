"""Cache tensor-factor actions and evaluate PBW words as sparse vectors."""
from collections import Counter, defaultdict
from functools import lru_cache

from d4_weight_bgg import WeightQuotient, sorted_insert


class VectorWeightQuotient(WeightQuotient):
    def __init__(self, *args):
        super().__init__(*args)
        self.segment_action = lru_cache(120_000)(self.segment_action)
        self._operator = None

    def segment_action(self, generator, segment, values):
        direct = Counter()
        coupled = Counter()
        exterior = segment != 0
        for position, value in enumerate(values):
            action = self.actions[segment].get((generator, value), ())
            if not action:
                continue
            remaining = values[:position] + values[position+1:]
            for new, coefficient in action:
                if segment == 1 and new in self.phi:
                    horizontal_sign = (-1) ** (len(remaining)-position)
                    for n, u, phi_coefficient in self.phi[new]:
                        coupled[remaining, n, u] -= coefficient * phi_coefficient * horizontal_sign
                else:
                    replacement, target_position = sorted_insert(remaining, new, exterior)
                    if replacement is not None:
                        sign = (-1) ** (target_position-position) if exterior else 1
                        direct[replacement] += coefficient * sign
        return tuple(direct.items()), tuple(coupled.items())

    def root_action(self, generator, term):
        symmetric, horizontal, vertical = term
        image = Counter()
        for replacement, a in self.segment_action(generator, 0, symmetric)[0]:
            image[replacement, horizontal, vertical] += a
        direct, coupled = self.segment_action(generator, 1, horizontal)
        for replacement, a in direct:
            image[symmetric, replacement, vertical] += a
        for (remaining, n, u), a in coupled:
            replacement, pos = sorted_insert(vertical, n, exterior=True)
            if replacement is not None:
                inserted, _ = sorted_insert(symmetric, u)
                image[inserted, remaining, replacement] += a * (-1) ** (len(vertical)-pos)
        for replacement, a in self.segment_action(generator, 2, vertical)[0]:
            image[symmetric, horizontal, replacement] += a
        return tuple((key, a) for key, a in image.items() if a)


    def evaluate(self, operator, term):
        if self._operator is not operator:
            self._operator = operator
            self._operator_trie = {}
            for word, coefficient in operator:
                branch = self._operator_trie
                for generator in word:
                    branch = branch.setdefault(generator, {})
                branch[None] = branch.get(None, 0) + coefficient

        combined = defaultdict(int)

        def visit(node, values):
            coefficient = node.get(None, 0)
            if coefficient:
                for key, value in values.items():
                    combined[key] += coefficient * value
            for generator, branch in node.items():
                if generator is None:
                    continue
                image = defaultdict(int)
                for key, value in values.items():
                    if value:
                        for result, scalar in self.root_action(generator, key):
                            image[result] += scalar * value
                if image:
                    visit(branch, image)

        visit(self._operator_trie, {term: 1})
        return combined
