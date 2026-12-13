# Proof framework for the SL6 b=3 certificates

Date: 2026-12-13.

This note explains how the algebraic constructions and finite computations
combine into a characteristic-zero proof. Numerical rank hypotheses are supplied
by the final `SL6_B3_CERTIFICATE.json` and its readable `.txt` companion. This
note does **not** assert that all required calculations have finished.

## 1. The conditional conclusion

Put G=SL6, N=15, and

\[
E=E_{a+3}^{-2a},\qquad i=a-3,\qquad
C^q_\lambda=\bigoplus_{\ell(w)=q}E[w\cdot\lambda].
\]

Here E is the B-module whose associated bundle is the indicated homogeneous
piece of the pushforward of polyvector fields on T*(G/B). Its center
contribution is H^i(G/B,G×_B E). The sheaf-cohomology BGG theorem identifies
its L_lambda multiplicity space with H^i(C_lambda), in the conventions below.
[1, Proposition 2.12; 2, Section 3]

**Conditional proposition.** Suppose every nonzero highest-weight candidate in
the exhaustive support file is covered by either a valid outgoing-minor
certificate satisfying Section 5, or diagram symmetry from such a certificate.
Then the b=3 center column is G-trivial. A pair with no degree-i BGG term needs
no differential calculation. An unresolved or rejected candidate remains an
obstruction to this conclusion; support alone does not assert occurrence.

This proposition concerns one column. It does not prove full-center
G-invariance, normality of the isospectral commuting variety, or a new-rank
statement for SL7 or SL8.

## 2. An integral free module, including its extensions

Choose the lower Borel b=h+n, with u the upper root spaces. Over Z, let
S=Sym(u), use matrix units and simple coroots, and identify u with n* by the
trace pairing. The map

\[
\Delta:S\otimes b\longrightarrow S\otimes(g\oplus n),
\qquad x\longmapsto x+\phi(x),
\]

uses the adjoint tensor phi(x) in u⊗n. Projection onto the b part of g is the
identity. Its cokernel is therefore free over S, with basis u⊕n. Exterior
powers and homogeneous components give the integral basis

\[
E_{a+3}^{-2a}\cong_{\mathbb Z,T}
\bigoplus_{s=0}^{3}\operatorname{Sym}^{s}u\otimes
\Lambda^{3-s}u\otimes\Lambda^{a+s}n.
\tag{1}
\]

Terms with a+s>N vanish. This is a free-module and T-character decomposition,
not a B-module direct sum. In the action, a bracket [x,u] may acquire a Borel
component beta; substituting beta=-phi(beta) mixes neighboring summands.
Ignoring this substitution would compute the wrong module. The construction
and transported action are detailed in `MODULE_NORMAL_FORM.md` and implemented
in `typeA_normal_form.py`; their complex-vector-space version is [1, Lemmas
2.16, 2.19 and Corollary 2.18].

The historical uncrossed exterior convention is equivalent to standard
exterior multiplication: rescale the component of g-exterior degree r by
(-1)^(r(r-1)/2). This is an integral equivariant change of conventions. Thus
the actual action and all weight-space bases have an integral model without
denominators from quotient row reduction.

## 3. Exhaustive support and its uniform explanation

For SL6 the only possible nonzero highest weights in this column are

\[
\theta,\quad\omega_2+\omega_4,\quad2\omega_3,\quad
2\omega_1+\omega_4,\quad\omega_2+2\omega_5,\quad2\theta.
\tag{2}
\]

The uniform proof is in `UNIFORM_B3_SUPPORT_LEMMA.md`. Briefly, write a weight
of the s-summand as nu=gamma-sum(A), with gamma a sum of three positive roots
and A a positive-root subset of size a+s. If nu=w dot lambda and ell(w)=a-3,
the inversion-set transformation gives

\[
\lambda=w^{-1}\gamma-\sum_{\beta\in B}\beta,\qquad
|B|=3+s+2|I\setminus A|.
\tag{3}
\]

B is a subset of positive roots. Prefix sums bound the positive-coordinate
mass of dominant lambda by three. At mass three, all transformed gamma roots
must join its positive and negative coordinate blocks. The partitions of three
on those blocks are (3),(2,1),(1,1,1), and their possible internal B subsets
have sizes at most 0,1,2. Cardinality and exterior distinctness eliminate all
mass-three patterns except (1,1,1,0,...,0,-1,-1,-1). In SL6 this is 2omega3;
the smaller masses give the other entries of (2).

`sl6_b3_full_support.json` supplies the precise candidate pairs and complete
chain dimensions. It enumerates the character (1) with integer multiplicities.
For each regular nu+rho, decreasing rearrangement uniquely recovers lambda+rho
and the Weyl length; singular shifted weights give no dominant dot-orbit term.
Thus the support enumeration has no externally selected list of weights.

## 4. Authenticate the BGG complex before using any rank

For an edge s→t, the cached polynomial P_(s,t) in U(n) has positive-root
multidegree s dot lambda-t dot lambda, hence actual h-weight
t dot lambda-s dot lambda. The audit checks that it is nonzero and that

\[
e_rP_{s,t}v_{s\cdot\lambda}=0
\quad\text{for every simple positive generator }e_r.
\]

It consequently defines a Verma embedding M(t dot lambda)→M(s dot lambda).
For a diamond, both composite embeddings belong to the same one-dimensional
Verma Hom space [2, Proposition 2.1]. They are nonzero because U(n) is a domain.
They are therefore proportional; equality of their exact leading PBW terms
forces the proportionality scalar to equal one. The audit compares these
terms for every diamond, after checking every edge. Leading terms alone would
be insufficient without those Verma-homomorphism checks.

Signs making every diamond anticommute produce the BGG resolution: exactness
for such nonzero edge normalizations is [2, Theorem 2.6]. Its uniqueness up to
isomorphism is [2, Theorem 2.7].

**Operator convention matters.** We use left Verma modules and
phi_P(a v_t)=aP v_s. Under the h-equivariant identification
Hom_U(n)(M_s,E)^h≅E[s dot lambda], precomposition sends
e to P e. Hence the diamond product is
P_(t,u)P_(s,t), and a PBW word acts on E from its rightmost factor first.
No additional reversal of the polynomial is inserted in this convention.
If Verma maps are represented using the opposite algebra or an anti-
automorphism, that conversion must also be applied to the action; one cannot
transfer the singular-vector/leading-term certificate across conventions
silently. The current convention agrees with the independently checked A2
formula and the published map construction [1, Corollary 2.13; 2, Section 2.2].

See `BGG_VERMA_LEADING_CERTIFICATE.md` for the proof and
`bgg_leading_diamond_validation.json` for comparisons with expanded products.

## 5. Why one outgoing minor proves vanishing over Q

The total graded Hochschild identification gives

\[
HH^s(u_0)\cong
\bigoplus_{q+j+k=s}H^q(G/B,\mathcal E_j^k).
\tag{4}
\]

Use any permitted root-of-unity order: in type A it suffices to choose an odd
ell>m coprime to m. The geometric modules do not depend on that choice.
Since the Hochschild cohomology of an ordinary degree-zero algebra vanishes
in negative degrees, (4) implies

\[
H^q(G/B,\mathcal E_{a+3}^{-2a})=0\quad(q<i=a-3).
\tag{5}
\]

This uses total degree q+j+k, not unweighted HKR degree q+j.
[3, Theorem 7; 4, Theorem 2.3; 1, Theorem 2.5 and equation (1)]

Put c_q=dim C^q_lambda. Exactness below i forces the rational incoming rank
and the required outgoing rank to be

\[
r_{\rm in}=\sum_{q=0}^{i-1}(-1)^{i-1-q}c_q,
\qquad R=c_i-r_{\rm in}.
\tag{6}
\]

For i=0 the empty sum is zero. The true rational complex identity gives
rank_Q(d_i)≤R. An R×R minor of d_i that is nonzero modulo a prime avoiding its
denominators proves rank_Q(d_i)≥R. Hence equality holds and H^i(C_lambda)=0.

The free integral module from Section 2 and audited rational operators justify
reduction; the supplied caches are integral. There is no assumption that
the incoming modular rank equals r_in. A smaller modular outgoing rank does
not establish characteristic-zero nonvanishing. When R=0, rational exactness
below i already proves the desired vanishing.

## 6. Transport the asymmetric pair in the same bidegree

The automorphism X↦-J X^T J^(-1), with antidiagonal J, preserves b,n,u and the
trace pairing. It intertwines Delta and every tensor operation above, and
induces an automorphism of G/B. Thus each H^q(G/B,E_j^k) is isomorphic to its
diagram twist, with q,j,k unchanged. On dominant weights this sends lambda to
-w0 lambda. In particular the two asymmetric weights in (2) have equal
multiplicities in every bidegree. This reduction concerns the full module and
cohomology, not just their characters; see `TYPE_A_DIAGRAM_DUALITY.md`.

## 7. Reproduce and interpret the final certificate

`typeA_bgg_general_cache.py` constructs and authenticates the rational maps.
`verify_typeA_center_bgg.py --outgoing-only` constructs each required outgoing
matrix and records its modular minor witnesses. For example:

```bash
python verify_typeA_center_bgg.py --a 12 --b 3 --label omega2_omega4 --cache sl6_omega2_omega4_bgg_maps_full.jsonl --outgoing-only
python certify_sl6_b3.py
```

The aggregate checker verifies support completeness, chain dimensions, source
and operator hashes, matrix data, and the determinants of the selected minors;
it then propagates validated vanishings by Section 6. Read its unresolved and
rejected lists before concluding that the conditional proposition applies.
Only a final certificate with no unresolved or rejected candidates establishes
the entire stated column. This framework supplies the reasoning; the final
certificate supplies the actual finite rank hypotheses.

## References

1. N. Hemelsoet and R. Voorhaar, *On certain Hochschild cohomology groups for
   the small quantum group*, arXiv:2104.05113.
   https://arxiv.org/html/2104.05113v1
2. N. Hemelsoet and R. Voorhaar, *A computer algorithm for the BGG resolution*,
   arXiv:1911.00871, especially Proposition 2.1 and Theorems 2.6–2.7.
   https://arxiv.org/pdf/1911.00871
3. R. Bezrukavnikov and A. Lachowska, *The small quantum group and the Springer
   resolution*, Theorem 7. https://arxiv.org/pdf/math/0609819
4. A. Lachowska and Y. Qi, *The center of small quantum groups I: the principal
   block in type A*, Theorem 2.3. https://arxiv.org/html/1604.07380v3
