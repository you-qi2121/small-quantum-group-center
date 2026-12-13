# Independent audit of the flag-induction BGG conventions

This audit concerns Section 5 of `type_A_flag_induction_source.txt` and the
associated finite-rank calculations. It leaves all earlier center
certificates and their source files unchanged. The induction's enumeration
and geometric hypotheses are separate inputs to the combined project
certificate; the checks here establish the stated BGG conventions and the
specific rows listed below.

## Findings

The convention, chart action, singular-vector normalization, and Hessian
diagnostic pass the audit. A new implementation of the positive-root
coefficient module reproduces both rank-four rows over the rationals and
the largest rank-five row modulo the note's prime, 1009:

| \(n\) | \((r,s)\) | \(d=r+s-2\) | \((\dim C^{d-1},\dim C^d,\dim C^{d+1})\) | Ranks |
|---|---|---|---|---|
| 4 | (3,3) | 4 | (6,3,0) | (3,0), exactly over \(\mathbb Q\) |
| 4 | (3,4) | 5 | (26,4,0) | (4,0), exactly over \(\mathbb Q\) |
| 5 | (5,6) | 9 | (4251,950,112) | (838,112), modulo 1009 |

The rank-five matrices compose to zero **exactly**, with 51,027 nonzero
scalar products accumulated and cancelled using exact rational arithmetic.
Their entries are integers. The two modular ranks sum to 950, so the
rational cohomology vanishes: reduction gives rank lower bounds, and the
characteristic-zero complex identity gives the matching rank-sum upper
bound. This argument makes no assumption that characteristic-\(p\)
cohomology or negative Hochschild degrees already vanish.

Files `flag_audit_n4_positive_F.json` and
`flag_audit_n5_largest_positive_F.json` record the dimensions, ranks, matrix
digests, operator-cache hashes, source hashes, and checks. Their producing
code is `flag_audit_positive_F.py`. That code does **not** import the
existing `NormalFormE` implementation. The independently audited Verma
operators and deterministic sign solver are shared mathematical inputs.

## 1. Permutations and the upper-Borel twist

The existing `TypeABGGMaps` convention sends a coordinate vector (v) to
the vector with coordinate (v_i) in position (w(i)). Section 5 instead
uses the reordered vector with entries (v_{p_i}). Thus its permutation
is \(p=w^{-1}\); Bruhat lengths agree.

With \(\rho_i=-i\), the ordinary Verma weight is

\[
\mu_i=\lambda_{p_i}-p_i+i=z_i+i.
\]

Negative transpose \(\tau(X)=-X^T\) exchanges the Borels, changes this
weight to \(-\mu\), and converts the Verma resolution to the upper
nilradical convention. Consequently the fiber weight in the note is

\[
-\mu_i=-i-z_i,
\]

exactly as stated. Applying the cochain identification does not reverse
operator words: the rightmost factor acts first.

For a cover swapping positions \(i<j\) with \(p_i<p_j\), the ordinary
Verma weight falls by
\((z_i-z_j)(\varepsilon_i-\varepsilon_j)\). The corresponding upper
operator therefore raises the fiber weight by this amount.

There is a useful label distinction in comparing the two bundle models.
The note's parameter \(\lambda\) labels an occurrence of
\(L_\lambda^\vee\) in \(H(F_{r,s})\). Under the stated Serre duality,
the dual cohomology has an occurrence of \(L_\lambda\). Thus the same
parameter \(\lambda\) is fed to the existing negative-Borel BGG complex
when using the note's labels. If an input instead specifies the actual
highest weight of the representation in \(H(F)\), that input is dualized.
All weights in the present rank-four/rank-five checks, and the three
proposed rank-six obligations, are self-dual, so this distinction does not
alter those numerical results.

## 2. The chart action and its Hessian

The new code symbolically constructs the lower-unitriangular matrix
\(g=I+Z\), computes

\[
-e_k g+g\,(g^{-1}e_k g)_{\mathrm{upper}},
\]

and verifies every lower entry against the displayed coordinate formula.
This is an exact polynomial identity, checked in ranks four and five.

It also has a direct proof in every rank. Put \(t=g_{k+1,k}\).
Since \(g^{-1}e_k g\) is the outer product of column \(k\) of
\(g^{-1}\) and row \(k+1\) of \(g\), triangularity gives
\[
(g^{-1}e_k g)_{\mathrm{upper}}
=tE_{kk}+E_{k,k+1}-tE_{k+1,k+1}.
\]
Substitution and taking entry \((v,u)\), \(u<v\), gives exactly the
note's displayed linear and quadratic terms. Thus the formula used in
rank six does not rely on extrapolating the small-rank symbolic checks.

For two even coordinate functions \(x,y\), anticommutation of the two
odd derivations gives

\[
d_2d_1(xy)=\gamma_x y-\alpha_x\beta_y
                         -\alpha_y\beta_x+x\gamma_y.
\]

Therefore the quadratic coordinate term contributes precisely the
negative Hessian expression in Section 5. In particular,
\(e_k\gamma_{k,k+1}=-2\alpha_{k,k+1}\beta_{k,k+1}\); the repeated
term must not be discarded.

The implementation uses a free supercommutative algebra, with all alpha
letters before all beta letters and gamma letters even. When a gamma is
replaced by an alpha-beta pair, moving the new alpha through the old beta
wedge supplies an additional \((-1)^{\#\beta}\) before sorting the
two exterior factors. This sign is distinct from the Hessian's displayed
minus sign.

Commutation and Serre relations are checked on every alpha, beta, and
gamma generator. Since the actions are even derivations, these generator
identities verify the resulting positive-nilradical representation on
every homogeneous component of the free superalgebra.

## 3. Non-simple root vectors require their own sign

For matrix-unit PBW conventions the actual twist is

\[
\tau(E_{ba})=-E_{ab}\qquad(a<b).
\]

Thus a PBW word of length \(t\) receives \((-1)^t\). This is not, in
general, the same as putting one uniform sign on all PBW terms of an
edge. Their PBW lengths can differ.

In a word written entirely in simple generators, all words on the same
edge have the same length, equal to its simple-root height. Replacing
every simple \(f_i\) by \(e_i\) consequently differs from the actual
negative-transpose twist by one harmless scalar sign per edge. Its two
diamond-path products agree, because total simple-root height is
additive. This justifies the note's simple-word prescription.

`flag_audit_non_simple_twist.py` verifies the full negative matrix-unit
bracket identities after twisting, on all free-algebra generators:
648 tests in rank four and 3,000 in rank five. A naive unsigned transpose
fails 52 and 210 of these respective tests. The correct twist passes all
tests. It also checks the diagnostic arrow on both source vectors by
comparing its simple-word action with the twisted cached PBW action; the
two differ by the expected overall minus sign, since the edge has height
three. Results are in `flag_audit_non_simple_twist.json`.

## 4. Simple-word singular equations and normalization

For a simple letter \(f_l\) at a given position of an ordinary Verma
word, commuting \(e_l\) through the word deletes that letter and
contributes

\[
\langle\mu,\alpha_l^\vee\rangle
-\left\langle\text{sum of suffix roots},\alpha_l^\vee\right\rangle
=z_l-z_{l+1}-1
-\left\langle\text{sum of suffix roots},\alpha_l^\vee\right\rangle.
\]

This confirms the coefficient in Section 5. The audit independently
applies this deletion rule to the diagnostic polynomial and verifies all
raising-operator equations, then checks that its PBW straightening is
exactly the previously audited cached Verma map.

The coefficient-sum normalization also has a precise algebraic meaning.
The abelianization of \(U(\mathfrak n_-)\) is the polynomial algebra on
the simple-root generators; non-simple negative root vectors vanish.
For a homogeneous simple-word polynomial of multidegree \(\delta\),
its image is the coefficient sum times the commutative monomial
\(f^\delta\). If this sum is one on every edge, both diamond
composites have the same nonzero abelianization. They are nonzero Verma
maps with the same endpoints. The standard dimension bound
\(\dim\operatorname{Hom}(M(\mu),M(\nu))\le1\) makes them
proportional; their equal nonzero abelianizations force the scalar to be
one. This is an exact characteristic-zero argument for unsigned diamond
commutativity, followed by the usual opposite-path BGG signs.

No claim that an arbitrary polynomial has nonzero abelianization is
needed: the normalization must be checked for the actual edge maps. The
audit finds coefficient one on all 58 rank-four edges and all 444
rank-five edges in the supplied caches. Their independent full audits
already check singularity and all 63 and 778 rational diamonds.

## 5. The diagnostic genuinely detects a lost extension

For the arrow \(1302\to2301\), the polynomial in the note has
coefficient sum one, agrees with the cached Verma operator, and gives

\[
\alpha_{12}\alpha_{13}\beta_{02}\beta_{12}\gamma_{12}
\longmapsto
16\alpha_{02}\alpha_{12}\alpha_{13}\beta_{02}\beta_{12}\beta_{13}.
\]

The source weight space has dimension two, and both basis vectors contain
one gamma. Deleting the Hessian makes this entire arrow zero. Recomputing
the rank-four \((3,3)\) row then changes the incoming rank from three to
two while the outgoing map remains zero. The resulting spurious
cohomology has dimension exactly one over \(\mathbb Q\). This verifies
the note's diagnostic quantitatively.

## Reproduction and scope

Run the following commands from the project directory:

```bash
python flag_audit_positive_F.py --n 4 --case 3,3 --case 3,4 \
  --cache audit_bgg_block_validation/A3_2theta_block.jsonl \
  --output flag_audit_n4_positive_F.json
python flag_audit_positive_F.py --n 5 --case 5,6 \
  --cache flag_sl5_2theta_bgg_maps.jsonl \
  --output flag_audit_n5_largest_positive_F.json
python flag_audit_non_simple_twist.py
```

The separate new driver `flag_audit_positive_F_certificate.py` supports
other highest-weight parameters and stores exact integer CSR matrices,
coordinate bases, and minors taken from the original matrices. It includes
dimension-only screening and resource guards; it does not imply that all
rank-six obligations have been verified.

For the BGG construction and the one-dimensional Verma-Hom theorem, see
Hemelsoet–Voorhaar, *A computer algorithm for the BGG resolution*,
[arXiv:1911.00871](https://arxiv.org/abs/1911.00871), Proposition 2.1,
Theorem 2.6 and Section 3. The exact sign, normalization, and integral
rank arguments here concern the explicitly recorded models and caches.
