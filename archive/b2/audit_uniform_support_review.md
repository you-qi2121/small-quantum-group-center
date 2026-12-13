# Independent review of the uniform first-two-column support argument

Date: 2026-12-13.

Reviewed file: `UNIFORM_B1_B2_SUPPORT_LEMMA.md`.

**Verdict:** The stated implications follow from the exact T-character and
the BGG term formula. No finite-rank extrapolation is needed. The argument
proves only support exclusions; it does not establish adjoint vanishing in
column b=2 or full invariance of the center in any new rank.

## Points checked

1. The exterior negative-root contribution is a subset A of size a+s, while
   the two positive contributions together give a sum gamma of exactly b
   positive roots. The special distinctness used when b=2,s=0 is valid.
2. With I={alpha>0: w^-1 alpha<0}, the two pieces of the transformed B are
   disjoint positive-root subsets. An overlap would force two original
   positive roots to be negatives of each other. The rho identity gives
   lambda=w^-1 gamma-sum(B) with the signs in the note, and
   |B|=a+s-length(w)+2|I\A|. No inclusion I subset A is assumed.
3. lambda is in the root lattice: the original nu is, and rho-wrho is in the
   root lattice. Therefore dominant lambda has decreasing **integer**
   e-coordinates with sum zero. This justifies the partition classification.
4. An arbitrary signed root has each prefix cut in {-1,0,1}; every positive
   root has nonnegative cuts. Thus max prefix(lambda)<=b, irrespective of
   signs among the transformed roots. For a decreasing zero-sum vector this
   maximum is exactly its total positive-coordinate mass.
5. For b=1 a nonzero lambda must be theta. Every cut is then 1, forcing the
   sole transformed root to be theta and B empty, contrary to |B|>=1+s.
6. For b=2 and mass(lambda)=2, a cut equal to 2 forces **both** transformed
   roots to be positive and cross that cut. The four possible patterns have
   the endpoint restrictions stated in the note. The difference delta has
   height at most 2; if the two transformed roots are distinct, its height
   is at most 1. Since each member of B has height at least 1, these bounds
   already contradict |B|>=2+s for every s=0,1,2. This is also a slightly
   shorter formulation of the final cardinality comparison.

## Small-rank boundary cases

For m=2 only the concentrated mass-two pattern (2,-2) exists. For m=3 the
split-on-both-sides pattern does not exist. For m=4 that pattern is
(1,1,-1,-1), and its middle cut is cut 2; the first and last cuts remain
distinct, so the proof applies without adjustment. Fundamental-weight labels
can coincide at these ranks, but the coordinate classification in the note
handles this correctly.

The proof does not use a+b<=N, a>b, or injectivity of any BGG differential.
The degree condition length(w)=a-b is used only to get |B|>=b+s. Therefore
the claim includes the diagonal whenever its cohomological degree is defined,
but it still allows the adjoint in the b=2 diagonal degree-zero chain term.

## Independent finite checks

`audit_uniform_support.py` exhausts all signed roots for the b=1 comparison
and all ordered pairs of signed roots for all mass-two dominant patterns,
for m=2,...,8. These are more possibilities than can arise as a fixed Weyl
transform of a specific character summand. The computed maximum heights of
delta (unrestricted pair / distinct pair) are:

| Mass-two coordinate pattern | Maximum heights |
| --- | --- |
| (2,0,...,0,-2) | 0 / no admissible distinct pair |
| (2,0,...,0,-1,-1) | 1 / 0 |
| (1,1,0,...,0,-2) | 1 / 0 |
| (1,1,0,...,0,-1,-1) | 2 / 1 |

All checks passed. Results are in `audit_uniform_support_results.json`.
These finite checks are supplementary; the uniform proof above stands on
the subset transformation and cut argument.
