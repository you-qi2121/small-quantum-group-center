# Type A center G invariance: completed b=2 column for sl6

Date: 2026-12-13.

## Main results

We have established, within the standard geometric/BGG description of the center:

1. For every sl_m, the full b=1 column is G-trivial.
2. For every sl_m, the only possible nontrivial irreducible representation in the b=2 column is the adjoint representation.
3. For sl6, every adjoint multiplicity in the b=2 column vanishes. Thus every z_0^{a,2}, for 2<=a<=15, is SL6-trivial.

The first two statements have uniform combinatorial proofs in UNIFORM_B1_B2_SUPPORT_LEMMA.md, independently reviewed. The third has exact matrix certificates and a characteristic-zero lifting argument.

We have not proved the full equality z_0=z_0^G for sl6, sl7 or sl8. The higher columns remain, and the normality/S2 problem for the reduced isospectral commuting variety remains unresolved here.

## Conventions and the computed groups

Let N=15 and theta=omega_1+omega_5=(1,0,0,0,0,-1). In the manuscript's grading,

\[
i=a-b,\qquad j=a+b,\qquad k=-2a.
\]

The multiplicity of the adjoint in z_0^{a,2} is the cohomology in degree i=a-2 of

\[
C^q_\theta(E)=\bigoplus_{\ell(w)=q} E[w\cdot\theta],
\qquad E=E_{a+2}^{-2a}.
\]

The implementation uses a lower Borel, so that n consists of lower matrix units and u of upper ones. This choice is equivalent to the manuscript's opposite Borel convention.

## Complete rank table

The ranks below were computed exactly over F_1000003. The integral construction and exact rational BGG identities make each zero a characteristic-zero vanishing certificate.

| a | i=a-2 | dim C^(i-1) | dim C^i | dim C^(i+1) | rank d_(i-1) | rank d_i | adjoint multiplicity over Q |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 2 | 0 | 0 | 52 | 366 | 0 | 52 | 0 |
| 3 | 1 | 19 | 172 | 861 | 19 | 153 | 0 |
| 4 | 2 | 38 | 309 | 1443 | 35 | 274 | 0 |
| 5 | 3 | 48 | 429 | 1943 | 46 | 383 | 0 |
| 6 | 4 | 54 | 502 | 2056 | 52 | 450 | 0 |
| 7 | 5 | 54 | 443 | 1730 | 52 | 391 | 0 |
| 8 | 6 | 33 | 319 | 1159 | 31 | 288 | 0 |
| 9 | 7 | 18 | 181 | 576 | 18 | 163 | 0 |
| 10 | 8 | 7 | 67 | 195 | 7 | 60 | 0 |
| 11 | 9 | 0 | 16 | 30 | 0 | 16 | 0 |

For a=12,13,14,15, the adjoint does not occur in the center-degree chain group at all. Complete dominant-weight inversion confirms that the trivial type is the only possible type there.

This includes the diagonal a=b=2 and the part above the Lefschetz midpoint; no uncomputed diagonal or reflected case is being counted as a new differential verification.

For the originally targeted a=8 calculation, the preceding differential also has rank 2:

\[
C^4=\mathbb Q^2\longrightarrow C^5=\mathbb Q^{33}
\longrightarrow C^6=\mathbb Q^{319}\longrightarrow C^7=\mathbb Q^{1159},
\]
\[
\operatorname{rank}d_4=2,\quad
\operatorname{rank}d_5=31,\quad
\operatorname{rank}d_6=288.
\]

The rank 31 of the incoming map is essential; assuming it were injective would give the wrong bookkeeping.

## Uniform support proof

A weight in the s-th character summand has the form

\[
\nu=\gamma-\sum_{\alpha\in A}\alpha,\qquad |A|=a+s,
\]

where gamma is a sum of b positive roots, with the b-s exterior roots distinct. If nu=w dot lambda and length(w)=a-b, define

\[
I=\{\alpha>0:w^{-1}\alpha<0\},
\quad
B=w^{-1}(A\setminus I)\sqcup[-w^{-1}(I\setminus A)].
\]

Then B is a subset of positive roots and

\[
\lambda=w^{-1}\gamma-\sum_{\beta\in B}\beta,\qquad
|B|=b+s+2|I\setminus A|\ge b+s.
\]

For prefix sums L_r(x)=x_1+...+x_r, every positive root has nonnegative prefix sums and every signed root has prefix sums at most one. Therefore

\[
\sum_{\lambda_i>0}\lambda_i=\max_rL_r(\lambda)\le b.
\]

Here lambda is in the root lattice, so it has integer e-coordinates.

For b=1, the only nonzero dominant candidate is theta. Its prefix sums force w^{-1}gamma=theta and B empty, contradicting |B|>=1+s.

For b=2, the nonzero candidates besides theta have positive-coordinate sum two. There are four patterns: (2,...,-2), (2,...,-1,-1), (1,1,...,-2), and (1,1,...,-1,-1), when they fit the rank. Their prefix sums force |B|<=2. When s=0, the two exterior roots are distinct and the bound improves to |B|<=1. This contradicts |B|>=2+s in each of s=0,1,2. The full note proves each bound explicitly and checks low-rank overlaps.

## Integral module construction

The previous ambient quotient computation is replaced by a free integral normal form:

\[
E_{a+b}^{-2a}\cong_{\mathbb Z,T}
\bigoplus_{s=0}^{b}
S^s(u_{\mathbb Z})\otimes
\Lambda^{b-s}(u_{\mathbb Z})\otimes
\Lambda^{a+s}(n_{\mathbb Z}).
\]

This is an identification of the underlying module and T-character, not a decomposition into B-submodules. The mixed action term is retained.

Over A=Sym(u_Z), the defining map Delta(beta)=beta+phi(beta) has identity projection onto A tensor b_Z. Its cokernel is free with basis consisting of the upper g matrix units and the n matrix units. Exterior powers and homogeneous pieces give the displayed integral basis. Thus there are no quotient-denominator or weight-dimension jumps to control.

The historical missing exterior cross sign is an equivalent convention: multiplying the component of g-exterior degree r by (-1)^(r(r-1)/2) converts the usual sign convention into the old one. This sign change commutes with the ambient B-action.

## Why one prime proves the characteristic-zero vanishing

The PBW operators were constructed over Q and independently checked:

- all 3,708 edge maps have the correct weight and satisfy the Verma singular-vector equations;
- all 9,234 Bruhat diamonds commute exactly over Q;
- every PBW coefficient is integral;
- the edge signs make every diamond anticommute.

The sign system has 3,708 variables, rank 2,989, and 719 free variables. The latter equal the dimension of the vertex sign changes, so there is no additional sign family.

Together with the integral module action, these data define a genuine characteristic-zero BGG complex. For adjacent maps A and B, their modular ranks are lower bounds on their rational ranks, while BA=0 over Q gives

\[
\operatorname{rank}_{\mathbb Q}A+\operatorname{rank}_{\mathbb Q}B
\le \dim C^i.
\]

In every row of the table the modular ranks already sum to dim C^i. Consequently both inequalities are equalities, and H^i over Q is zero.

The characteristic-zero composition identity is obtained from the rational PBW identities, not inferred from the vanishing of a modular matrix product.

The saved certificate includes actual row/column indices and determinants of 23 positive-size nonsingular minors. Stored compositions were also checked exactly modulo the prime. SL6_B2_CERTIFICATE.json contains the rank witnesses, matrix hashes, support data and source hashes.

## Additional implementation checks

The normal-form implementation passed 99,117 exact integral Lie-bracket identities, including exhaustive b=3 checks on a small-rank module, all defining-relation reductions on twelve selected sl6 weight spaces, and 880 action comparisons with the old quotient. These finite checks validate the code; integral freeness and B-equivariance are proved structurally in MODULE_NORMAL_FORM.md.

The support audit uses integer character arithmetic and complete dominant inversion by sorting nu+rho. It does not start from a selected list of candidate highest weights.

For sl7, independent exhaustive support calculations confirm:

- b=1: only the trivial type for a=2,...,20 in the Lefschetz half;
- b=2: only 0 and theta for a=3,...,16;
- b=2: only 0 for a=17,18,19.

No sl7 differential vanishing is claimed. The uniform lemma applies to sl8 as well, but no full sl8 center calculation has been performed.

## Correction to earlier exploratory reasoning

The earlier claimed 53-dimensional “hypermatching lower bound” and the resulting 14-variable kernel reduction were not justified merely by assigning disjoint target summands: other blocks can still contribute to those targets. Those statements are withdrawn as proofs. The complete BGG matrices and explicit minors now establish the relevant vanishings independently.

The independently normalized Shapovalov edge maps remain useful for individual edge nonvanishing, but arbitrary edge normalizations must not be assembled into a differential. The complete rational square-compatible operators are used throughout the new certificates.

## Reproduction

Verified runtime: Python 3.12.16, NumPy 2.3.5, SymPy 1.14.0.

From the unpacked project directory:

    python reproduce_sl6_b2.py

To reconstruct the rational operators from scratch too:

    python reproduce_sl6_b2.py --rebuild-maps

To verify only the saved matrix/minor certificate:

    python certify_sl6_b2.py

To reproduce the sl7 support check:

    python verify_sl7_support.py

The bundle contains the exact operators, all ten sets of matrices, proof notes, verification code, support audits, outputs, and the updated working journal. No network access is needed to run the computations once Python dependencies are installed.

## Next mathematical target

For sl6, nontriviality can now first occur in columns b>=3. In b=3, with a>b and a+b<=15, the support calculation gives six possible nontrivial highest weights:

- theta;
- omega_2+omega_4;
- 2omega_3;
- omega_2+2omega_5;
- 2omega_1+omega_4;
- 2theta.

A separate useful target is a uniform proof of adjoint vanishing in b=2. The support theorem reduces that question in every rank to a single representation, and the integral action makes such a structural cancellation more accessible.

## Primary mathematical references

- Hemelsoet–Voorhaar, On certain Hochschild cohomology groups for the small quantum group, arXiv:2104.05113, sections 2.2–2.4: https://arxiv.org/html/2104.05113v1
- Published BGG map implementation: https://bgg-cohomology.readthedocs.io/en/latest/_modules/bggcohomology/compute_maps.html
- Published center module implementation: https://bgg-cohomology.readthedocs.io/en/latest/_modules/bggcohomology/quantum_center.html
- The supplied manuscript, Invariant center of type A small quantum groups, equation (1.1) and Corollary 5.2.

