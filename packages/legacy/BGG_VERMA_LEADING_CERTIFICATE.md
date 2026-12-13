# Exact BGG diamond certificates from Verma uniqueness and PBW leading terms

This note explains the verification method used in
`typeA_bgg_general_cache.py`. All computations and identities here are over Q;
the method uses no numerical tolerance or probabilistic identity test.

## 1. Certify the individual Verma embeddings

For each Bruhat edge s -> t, let P_(s,t) be the cached nonzero element of U(n).
The checker verifies its weight is s dot lambda - t dot lambda and computes

    e_i P_(s,t) v_(s dot lambda) = 0

exactly for every simple positive generator e_i. Therefore the prescription

    v_(t dot lambda) -> P_(s,t) v_(s dot lambda)

extends to a nonzero Verma-module homomorphism M(t dot lambda) -> M(s dot lambda).
The weight checks, nonvanishing, and singular-vector checks precede every
diamond check. No diamond is inferred from unchecked edge data.

## 2. Reduce a diamond to one scalar

For a complete Bruhat diamond s -> t1 -> u and s -> t2 -> u, its two composites
are represented by

    A = P_(t1,u) P_(s,t1),
    B = P_(t2,u) P_(s,t2).

These both define maps M(u dot lambda) -> M(s dot lambda). The products are
nonzero: U(n) is a domain by its PBW filtration, whose associated graded
algebra is the polynomial algebra Sym(n). Moreover,

    dim Hom_g(M(mu), M(nu)) <= 1.

Consequently A=cB for a unique nonzero rational number c. This uses the
classical uniqueness theorem for Verma homomorphisms, stated, for example,
in Hemelsoet--Voorhaar, *A computer algorithm for the BGG resolution*,
Proposition 2.1 (arXiv:1911.00871, PDF page 3):
https://arxiv.org/pdf/1911.00871

## 3. Determine that scalar without expanding either product

Write PBW monomials in the fixed ordered root basis and order them by

    (total PBW length, lexicographic exponent vector).

Commuting two root generators changes their product by a term of smaller PBW
length. Therefore leading exponent vectors add under multiplication and
leading coefficients multiply, with no additional sign or structure constant.
This statement holds for either product order.

For each edge the checker records its exact leading exponent vector and
rational leading coefficient. In each diamond it checks that the exponent
sums and coefficient products along the two paths agree. Since A and B are
already known to be proportional, equality of these leading terms forces
c=1. Thus the entire rational PBW products A and B are equal, although they
need not be materialized in memory.

This is an exact verification of the full diamond identity. Equality of
leading terms alone would be insufficient for arbitrary PBW polynomials;
the previously established Verma-homomorphism property and one-dimensional
Hom theorem are essential.

## 4. Exact division during map construction

The same PBW order also makes exact left or right division triangular. If
K*X=R has a solution, the leading monomial and coefficient of X are forced by
those of K and R. Subtract that multiple of K, then repeat. The leading term
strictly decreases; in a fixed positive-root weight there are finitely many
PBW monomials. Nonzero K has injective multiplication, so the quotient is
unique. Every computed quotient is additionally checked by expanding K*X
(or X*K) and comparing the result with R over Q.

The driver prefers available Bruhat squares with smaller total positive-root
height to reduce the size of these construction products. It checkpoints every
derived map. A bounded PBW memoization cache evicts exact intermediate results
when needed; eviction only causes recomputation and cannot change coefficients.

## 5. Validation and provenance

`bgg_leading_diamond_validation.json` records agreement with direct full-product
checks on complete A2 and A3 examples, including highest weight 2theta. The
same leading-term audit also passed on the complete SL6 adjoint cache:
3708 maps and 9234 diamonds, agreeing with the independently retained full
rational product audit of that cache.

Each new `.audit.json` and `.certificate.json` explicitly labels this diamond
verification method. Both contain `operator_cache_sha256` binding the result
to the exact JSONL bytes. The audit also records denominator primes, missing
edges, and all edge/diamond counts. The separate sign file solves and verifies
the complete odd-parity diamond system, making all signed squares anticommute.

Once the integral module action is applied, this supplies the characteristic-
zero complex identity needed to turn modular rank-sum certificates into
characteristic-zero cohomology vanishings.
