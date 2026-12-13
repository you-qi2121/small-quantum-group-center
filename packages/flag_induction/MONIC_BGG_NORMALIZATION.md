# Monic singular vectors give a compatible BGG system

## Statement

Work over a characteristic-zero field, with a fixed triangular decomposition
of a finite-dimensional semisimple Lie algebra and a dominant integral weight
\(\lambda\). Fix root-vector generators of \(U(\mathfrak n_-)\), their ordered
PBW monomials, and the graded lexicographic order on exponent vectors: compare
total PBW length first, then the exponent vector lexicographically.

For every Bruhat cover \(s\to t\), there is a **unique monic nonzero homogeneous
singular polynomial** \(P_{s,t}\) representing
\[
M(t\cdot\lambda)\longrightarrow M(s\cdot\lambda),
\qquad v_t\longmapsto P_{s,t}v_s.
\]
Here monic means that the coefficient of the greatest PBW monomial in the
chosen order is one. These independently normalized polynomials satisfy
every unsigned BGG diamond identity. Consequently, a collection of correctly
certified monic edge polynomials on any subset of edges extends uniquely to
the full unsigned monic system. Operators on unused edges need not be
constructed for a cohomology computation using only the selected edges.

The assertion concerns the unsigned operators. A valid BGG edge-sign system
is still required when assembling a differential with several components.

## Proof of multiplicativity of the leading term

For PBW monomials \(f^\alpha,f^\beta\), sorting their product gives
\[
f^\alpha f^\beta=f^{\alpha+\beta}
 +\text{terms of smaller total PBW length}.
\]
Indeed, each commutator replaces two generators by one. The coefficient of
the displayed term is one. The graded lexicographic order is additive:
adding the same exponent vector preserves strict inequalities. Thus for
nonzero PBW polynomials \(P,Q\),
\[
\operatorname{LM}(PQ)=\operatorname{LM}(P)\operatorname{LM}(Q),\qquad
\operatorname{LC}(PQ)=\operatorname{LC}(P)\operatorname{LC}(Q).
\]
In particular products of monic polynomials are monic and nonzero. This also
follows from the PBW filtration and the polynomial domain
\(\operatorname{gr}U(\mathfrak n_-)=\operatorname{Sym}(\mathfrak n_-)\).

## Verma uniqueness forces every diamond

For a Bruhat cover, the required nonzero Verma homomorphism exists and its
Hom space is one-dimensional. The PBW realization
\(M(s\cdot\lambda)=U(\mathfrak n_-)v_s\) is free, so normalizing its singular
polynomial's leading coefficient gives a unique monic representative.

For a diamond \(s\to t_1\to u\), \(s\to t_2\to u\), the two composites are
represented, in the convention fixed below, by
\[
P_{t_1,u}P_{s,t_1},\qquad P_{t_2,u}P_{s,t_2}.
\]
Both are nonzero maps from \(M(u\cdot\lambda)\) to \(M(s\cdot\lambda)\).
Verma-Hom uniqueness makes the two polynomials proportional. Proportional
nonzero polynomials have the same leading monomial; both leading coefficients
are one by multiplicativity. The proportionality constant is therefore one:
\[
P_{t_1,u}P_{s,t_1}=P_{t_2,u}P_{s,t_2}.
\]
There is no additional scalar compatibility to solve for the unsigned maps.
The same argument applies to any two directed paths with the same endpoints.

The standard BGG sign assignment makes the two signed path products opposite.
The resulting complex is the BGG resolution. Existence of the unused monic
polynomials follows from existence of each Verma embedding; uniqueness means
that each already certified monic polynomial is exactly its edge in this
global system. This proves the partial-cache assertion.

## Operator convention and anti-automorphisms

Use left modules and define
\[
\phi_{s,t}(a v_t)=aP_{s,t}v_s.
\]
This explains the composition order above. Under the **\(\mathfrak h\)-equivariant**
identification
\[
\operatorname{Hom}_{U(\mathfrak n_-)}(M(s\cdot\lambda),E)^{\mathfrak h}
 \simeq E[s\cdot\lambda],
\]
precomposition with \(\phi_{s,t}\) sends a vector \(e\) to
\(P_{s,t}e\). A PBW word therefore acts with its rightmost factor first.
The project's stored polynomials are directly checked by the raising-operator
equations in the source Verma module and act in exactly this convention.

If another implementation stores an opposite-algebra element or applies a
Chevalley/contragredient anti-automorphism, first transport it to the singular
polynomial in the convention above, certify it there, and normalize there.
An anti-automorphism may permute root generators or change signs, and those
changes must also be transported to the action on \(E\). Plain reversal of
products has the same associated-graded commutative monomial when it is part
of a genuine compatible anti-automorphism; that observation alone does not
certify a different convention. No extra reversal is used in the project's
current Verma-to-cochain identification.

For example, the type-A anti-involution fixing each simple negative generator
has
\(\tau(f_\beta)=(-1)^{\operatorname{ht}(\beta)-1}f_\beta\) on the standard
nonsimple root vectors. On a homogeneous polynomial of positive root
multidegree \(\delta\) and greatest PBW length \(D\), its leading coefficient
therefore acquires the factor \((-1)^{\operatorname{ht}(\delta)-D}\).
Reversing words while fixing every nonsimple root generator omits these
signs and generally fails to define an anti-automorphism. Checking monicity
after conversion to the stated singular-vector convention avoids this issue.

## What a targeted certificate must contain

For every operator actually used in the differential, check:

1. The endpoints are a genuine Bruhat cover for the stated \(\lambda\).
2. Its polynomial is nonzero, canonical, homogeneous of the required weight,
   and has leading coefficient one.
3. Every simple raising operator annihilates its image in the correct source
   Verma module, over \(\mathbb Q\).
4. The signs used in the differential come from a valid global BGG sign
   assignment, or from a separately proved assignment extending the needed
   edges.

The theorem then supplies all omitted unsigned diamonds and unused maps.
Wrong source weights, incorrect action conventions, or unverified singular
equations cannot be repaired by monic normalization.

Monic normalization can introduce rational denominators. To use a modular
minor, choose a prime avoiding the denominators in the **used** operators
and in the chosen module lattice. A nonzero modular minor then certifies a
rational rank lower bound. Unused operators need not have denominator bounds
at that prime: the full complex and the forced incoming rank are established
over \(\mathbb Q\), and only the outgoing matrix being reduced needs to be
defined modulo the prime. This is the setting of the negative-HH argument in
`BGG_B3_PROOF_FRAMEWORK.md`.

Existing complete-cache and full-diamond certificates are retained unchanged.
This theorem permits a smaller certificate for future targeted computations.

## References

The representation-theoretic inputs are Verma-Hom uniqueness and existence
of the Bruhat embeddings, together with exactness of the signed BGG complex.
See Hemelsoet–Voorhaar,
[A computer algorithm for the BGG resolution, arXiv:1911.00871](https://arxiv.org/abs/1911.00871),
Proposition 2.1 and Theorems 2.5–2.7. Section 3 explains the equivariant
Hom identification used for the cochain action. The explicit product order
also agrees with the published
[compute_maps implementation](https://bgg-cohomology.readthedocs.io/en/latest/_modules/bggcohomology/compute_maps.html).
The monic normalization argument above is the deduction needed here from
those inputs and the PBW multiplication formula.
