# Exact BGG diamond certification by Verma homomorphisms

**Independent review, 2026-12-13.** The `verma-leading` method in
`typeA_bgg_general_cache.py` certifies equality of rational PBW products. It
does so using exact singular-vector equations and uniqueness of Verma
homomorphisms, followed by an exact leading-term comparison. It does **not**
claim to expand every full diamond product. The mathematical argument below
explains why the resulting equality is nevertheless an equality of the
entire products over the rationals.

## 1. Input conventions and the edge check

Fix a dominant integral weight lambda, and use the usual highest-weight
Verma module convention. Write `v_w` for the highest vector of
`M(w dot lambda)`. For a Bruhat cover `s -> t`, the code stores a polynomial
`P_(s,t)` in the enveloping algebra of the negative nilpotent subalgebra.
The intended map is

\[
 \phi_{s,t}:M(t\mathbin{\cdot}\lambda)\longrightarrow
 M(s\mathbin{\cdot}\lambda),\qquad
 v_t\longmapsto P_{s,t}v_s.
\]

The audit checks the following over the rationals, before comparing any
diamonds:

1. The polynomial is nonzero, and every stored root index is valid.
2. Every word is in the chosen sorted PBW basis. This is checked explicitly,
   including for polynomials loaded from an existing cache.
3. Each monomial has root degree `s dot lambda - t dot lambda`.
4. Each positive simple root generator annihilates `P_(s,t) v_s`, using the
   exact `e_on_word` action and the source highest weight.

The simple positive generators generate the whole positive nilpotent Lie
algebra. Homogeneity and these annihilation equations therefore make the
displayed assignment a genuine nonzero Verma homomorphism. This step uses
neither a diamond identity nor a cohomological vanishing statement.

## 2. Why one leading coefficient determines a whole diamond

Consider the diamond `s -> t1 -> u` and `s -> t2 -> u`. Its two composite
homomorphisms send `v_u` respectively to

\[
 A v_s=P_{t_1,u}P_{s,t_1}v_s,
 \qquad
 C v_s=P_{t_2,u}P_{s,t_2}v_s.
\]

This product order is the order used by the implementation. A Verma module
is free of rank one over the negative enveloping algebra, and that algebra
is a domain by PBW: its associated graded algebra is a polynomial algebra.
Thus both composites are nonzero.

The classical Verma homomorphism theorem says that a Hom space between two
Verma modules has dimension at most one. Hence `A=c C` for a nonzero scalar
`c`. Applying the theorem over the complex numbers suffices here; the PBW
coefficients being compared are rational, and the eventual identity is a
rational identity.

For an ordered PBW word `f^alpha`, the code uses the key

\[
 (|\alpha|,\alpha)
\]

with lexicographic comparison of exponent vectors after comparison of total
PBW length. This is a multiplicative monomial order. Straightening a product
introduces commutators of smaller total PBW length, so

\[
 \operatorname{LT}(PQ)
 =\operatorname{LC}(P)\operatorname{LC}(Q)
       f^{\operatorname{exp}(P)+\operatorname{exp}(Q)}.
\]

Consequently the audit can obtain the leading term of each entire path
product directly from the two edge leading terms. It checks equality of
both exponent vectors and rational coefficients. Since the two entire
products were already known to be proportional, equal nonzero leading
coefficients force `c=1`. Thus `A=C` in the enveloping algebra, not merely in
its associated graded algebra.

The order is essential: the implementation uses the exponent-vector key
above, not lexicographic comparison of raw words of differing lengths.

## 3. Signs and the absence of circularity

Unsigned path equality is proved first. Separately,
`deterministic_signs` solves the complete Bruhat diamond equations over the
field with two elements and explicitly verifies

\[
 \epsilon_{s,t_1}\epsilon_{t_1,u}
 =-\epsilon_{s,t_2}\epsilon_{t_2,u}.
\]

Combining this equation with `A=C` gives the zero composite for each signed
diamond. Rank-two Bruhat intervals have exactly these two paths. The signed
maps therefore satisfy the complex identity. For a full set of nonzero edge
maps, the BGG theorem for arbitrary compatible scalars identifies this as a
BGG resolution; different compatible choices give isomorphic complexes.

There is no use of the desired center invariance, the rank calculation,
negative Hochschild-degree vanishing, or the desired diamond equality in
the proof of Verma Hom uniqueness. The edge singularity equations are
checked independently. Subsequent use of the BGG complex in the
characteristic-zero rank argument is therefore not circular.

The relevant classical statements are collected in Hemelsoet and Voorhaar,
*A computer algorithm for the BGG resolution*, arXiv:1911.00871v1:
[Proposition 2.1](https://arxiv.org/html/1911.00871v1#S2.SS1),
Proposition 2.2, and Theorems 2.6–2.7 in
[Section 2.2](https://arxiv.org/html/1911.00871v1#S2.SS2).
Proposition 2.1 gives Hom dimension at most one; Proposition 2.2 gives two
paths per diamond; Theorems 2.6–2.7 give exactness and uniqueness up to
isomorphism once the nonzero edge maps satisfy the complex identity.

## 4. Construction and implementation review

`TriangularMaps.solve_division` also uses the same multiplicative PBW order.
Each division step subtracts an actual rational PBW product, checks that
the leading key strictly decreases, and finally recomputes the full product
of the proposed quotient with the divisor. That final product must equal
the right-hand side exactly. Division constructs candidate edge maps; the
later singular-vector and diamond audits independently certify them.

`BoundedCanonical` changes only memoization. It calls the original exact
straightening recursion, and eviction merely causes exact recomputation.
The word and coefficient arithmetic is unchanged. Resource-limit failures
raise an exception rather than silently accepting an incomplete result.

The strengthened audit records `canonical_PBW_words_verified`, the number
of PBW words checked, and the precise `diamond_verification_method`. The
aggregate `certify_sl6_b3.py` independently checks valid root indices,
ordered words, nonzero coefficients, and the advertised counts of complete
and incomplete diamonds. It retains the method in its final report. Legacy
audit records lacking this field are explicitly labeled as legacy records
with absent method metadata; the new method is never labeled a fully
expanded product audit.

For the four completed nonadjoint SL6 caches, the requested full-graph scope
is 3,708 edges and 9,234 diamonds per highest weight. The strengthened
rerun checks every edge and diamond, and verifies that every operator-cache
byte remains unchanged. Its machine-readable count/hash record is
`audit_bgg_strengthened_rerun.json`. No large matrix rank or minor
calculation is part of that rerun.

The three early `omega2_omega4` matrix records retain their original partial
cache provenance. The aggregate checker additionally compares every map
in that audited partial cache with the completed cache, requires exact
agreement, and binds the completed cache to its full-graph rational audit
by SHA-256. Its final rational-audit record is therefore a full-graph
certificate even for these historical matrices. This comparison does not
modify any original matrix or cache record and avoids a separate argument
about extending a partially normalized BGG graph.

## 5. Scope of the aggregate SL6 b=3 result

The aggregate checker has no hard-coded assumption that only the initial
few cases exist. It reads all completed JSON/NPZ pairs and compares their
highest weights and chain dimensions with `sl6_b3_full_support.json`.
The five chosen representatives require 42 direct calculations. The type-A
diagram involution supplies the eight dual cases in the same `(a,b)`, for
50 nontrivial support slots in total. Either member of the one nontrivial
dual pair can serve as the computed representative.

A case is eliminated only when the independently checked outgoing minor
reaches the rank forced by exactness below the center degree. A smaller
minor leaves an unresolved candidate. The complete-column flag requires
every support slot to be resolved and no rejected input. It makes no
claim about the full center or normality.
