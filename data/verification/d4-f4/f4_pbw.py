"""Exact PBW normal ordering and long division for the F4 BGG replay."""
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from heapq import heapify, heappop, heappush
from math import comb

class PBW:
    def __init__(self, bgg, roots):
        self.bgg = bgg
        self.roots = roots
        self.index = {root: i for i, root in enumerate(roots)}
        g = bgg.LA
        self.brackets = {}
        for i, x in enumerate(roots):
            for j, y in enumerate(roots):
                terms = g.monomial(x).bracket(g.monomial(y)).monomial_coefficients()
                if terms:
                    (z, c), = terms.items()
                    self.brackets[i, j] = self.index[z], int(c)
                    assert c == int(c)
        self.multiply = lru_cache(120_000)(self.multiply)
        self.insert = lru_cache(120_000)(self.insert)
        self.monomial = lru_cache(32_000)(self.monomial)

    def insert(self, word, generator):
        if not word or word[-1] <= generator:
            return {word + bytes((generator,)): 1}
        y = word[-1]
        start = len(word.rstrip(bytes((y,))))
        prefix, suffix = word[:start], word[start:]
        result = {}
        z, factor = generator, 1
        # Move the inserted root past a power of y by the binomial
        # identity for repeated commutators.
        for k in range(len(suffix) + 1):
            coefficient = comb(len(suffix), k) * factor
            tail = suffix[k:]
            for normal, a in self.insert(prefix, z).items():
                for monomial, b in self.multiply(normal, tail).items():
                    result[monomial] = result.get(monomial, 0) + coefficient * a * b
            bracket = self.brackets.get((y, z))
            if bracket is None:
                break
            z, next_factor = bracket
            factor *= next_factor
        return {word: a for word, a in result.items() if a}

    def multiply(self, left, right):
        if not left or not right or left[-1] <= right[0]:
            return {left + right: 1}
        result = {}
        for word, c in self.insert(left, right[0]).items():
            for monomial, a in self.multiply(word, right[1:]).items():
                result[monomial] = result.get(monomial, 0) + c * a
        return {word: a for word, a in result.items() if a}

    def monomial(self, word):
        space = self.bgg.PBW
        return space._indices.prod(space._indices.gen(self.roots[i]) for i in word)

    @classmethod
    def priority(cls, word):
        # Among equal lengths, a larger exponent at the first differing
        # root corresponds to a lexicographically smaller root word.
        return -len(word), word


class Polynomial:
    def __init__(self, pbw, terms):
        self.pbw = pbw
        self.terms = terms

    def __mul__(self, other):
        terms = {}
        for left, u in self.terms.items():
            for right, v in other.terms.items():
                for word, a in self.pbw.multiply(left, right).items():
                    terms[word] = terms.get(word, 0) + u * v * a
        return Polynomial(self.pbw, {word: a for word, a in terms.items() if a})

    def monomial_coefficients(self):
        from sage.rings.rational_field import QQ
        return {self.pbw.monomial(word): QQ(c) for word, c in self.terms.items()}


def divide(pbw, problem):
    denominator = problem["known_LHS"].terms
    divisor = min(denominator, key=pbw.priority)
    coefficient = denominator[divisor]
    exponents = Counter(divisor)
    remainder = problem["RHS"].terms.copy()
    pending = [pbw.priority(word) for word in remainder]
    heapify(pending)
    queued = set(remainder)
    solution = {}
    left = problem["side"] == "left"
    while pending:
        _, leading = heappop(pending)
        queued.remove(leading)
        scalar = remainder.get(leading, 0)
        if not scalar:
            continue
        powers = Counter(leading)
        diff = powers - exponents
        assert len(leading) - len(divisor) == sum(diff.values()), problem["edge"]
        monomial = bytes(sorted(diff.elements()))
        quotient = Fraction(scalar, coefficient)
        if quotient.denominator == 1:
            quotient = quotient.numerator
        solution[monomial] = quotient
        for term, a in denominator.items():
            terms = pbw.multiply(term, monomial) if left else pbw.multiply(monomial, term)
            for word, b in terms.items():
                value = remainder.get(word, 0) - a * b * quotient
                if value:
                    remainder[word] = value
                    if word not in queued and word != leading:
                        heappush(pending, pbw.priority(word))
                        queued.add(word)
                else:
                    remainder.pop(word, None)
        assert leading not in remainder, problem["edge"]
    assert not remainder
    return Polynomial(pbw, solution)
