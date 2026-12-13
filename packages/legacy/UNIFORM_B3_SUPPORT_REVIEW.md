# Independent review of the uniform b=3 support proof

Date: 2026-12-13. Reviewed `UNIFORM_B3_SUPPORT_LEMMA.md` and its dependence on
the subset-transformation identity in `UNIFORM_B1_B2_SUPPORT_LEMMA.md`.

**Conclusion:** the proof is valid as a necessary support bound, conditional
only on the stated exact T-character and BGG-term description. No finite-rank
extrapolation or differential-rank assertion is used.

## Points checked

1. **Subset transformation.** With
   \(I=\{\alpha>0:w^{-1}\alpha<0\}\), the two pieces of
   \(B=w^{-1}(A\setminus I)\sqcup[-w^{-1}(I\setminus A)]\) consist of positive
   roots and are disjoint. The rho identity gives
   \(\lambda=w^{-1}\gamma-\sum_B\beta\), and the cardinality is exactly
   \(|B|=3+s+2|I\setminus A|\) in degree \(a-3\).
2. **Mass bound.** The resulting dominant weight is in the root lattice, so
   its decreasing coordinates are integers. Every cut sum of each transformed
   root is at most one, while each root of B has nonnegative cut sums. Hence
   its positive-coordinate sum is at most three. The mass-zero, mass-one and
   mass-two patterns are precisely the six lower-mass patterns listed.
3. **Saturated cuts.** In the mass-three case, every cut between the positive
   and negative endpoint blocks has cut sum three. Equality forces each of
   the three transformed roots to cross every such cut positively. All three
   therefore start in the positive block and end in the negative block.
   Every B-root has zero value on those cuts. This excludes roots crossing
   the block separation and also roots contained inside a zero middle block,
   since any such root crosses at least one of those zero cuts. Thus only
   roots internal to the positive or negative endpoint blocks remain.
4. **Endpoint enumeration.** The partitions of three have lengths at most
   three, so the table is an exhaustive calculation. For (3), only the empty
   subset exists. For (2,1), both subsets of the single positive root are
   allowed. For (1,1,1), the empty set, three singletons and the two stated
   pairs are the six admissible subsets of the eight possible subsets.
   The excluded pair and full set produce a negative third count, as stated.
   Thus the maximum B-subset cardinalities per block are 0,1,2.
5. **Exterior distinctness.** Except for the fully split pair, only the mixed
   pairs (2,1)/(1,1,1) can reach total cardinality three. They can do so only
   for s=0. Equality forces all three connecting roots to share one endpoint,
   with at most two possible opposite endpoints. They therefore comprise at
   most two distinct roots. This contradicts the three distinct roots in the
   exterior cube, and Weyl action preserves this distinctness. This step uses
   the actual exterior cube, not merely a three-root weight bound.
6. **Fully split refinement.** For (1,1,1)/(1,1,1), \(|B|\le4\). The exact
   formula in point 1 forces \(|B|=3\) at s=0 and \(|B|=4\) at s=1, with
   \(I\subseteq A\) in both cases. It rules out s=2,3. At s=1, two distinct
   exterior roots are required; having both endpoint count vectors equal to
   (3,0,0) gives only one distinct root and is correctly excluded.

The case with no zero coordinates is covered by its single separating cut.
Small ranks are handled by omitting coordinate patterns requiring more entries
than the rank parameter m. The proof bounds the center-degree chain term only;
it does not restrict every neighboring term to the same character summands and
does not establish cohomological vanishing for any surviving highest weight.

Combining this support theorem with the independent diagram-symmetry proof in
`BGG_STRUCTURAL_SHORTCUTS.md` reduces the six nonzero b=3 candidate types to
five calculations per bidegree when all candidates occur.
