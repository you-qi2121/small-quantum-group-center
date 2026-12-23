# Principal-block verification for SL₉, SL₁₀ and SL₁₁

The scripts check the finite calculations in the argument that the classical
group acts trivially on the principal-block center. The geometric inputs
and earlier rank computations are described below. The dimension formula
$(m+1)^{m-1}$ then gives the following totals.

| Group | Center dimension | G-invariant dimension |
| --- | ---: | ---: |
| SL₉ | 100,000,000 | 100,000,000 |
| SL₁₀ | 2,357,947,691 | 2,357,947,691 |
| SL₁₁ | 61,917,364,224 | 61,917,364,224 |

## Reproduce the calculation

Run these commands in order from the repository root with a current Node.js
release. Each script runs independently, prints JSON lines and throws an
error on a failed check. No packages or network access are required.
The final script does the largest matrix eliminations and takes the longest.

```sh
node verification/sl9-sl11/01-support.js
node verification/sl9-sl11/02-bgg5.js
node verification/sl9-sl11/03-bgg6.js
```

1. [Support](01-support.js) applies flag and Grassmannian projections.
   No nonzero weight survives in size nine. The projection to Gr(3,10)
   excludes the eleven remaining weights in size ten. For size eleven,
   the counts are **61 → 45 → 23 → 5 → 1**. The sole candidate is
   `(2,2,2,0,0,0,0,0,-2,-2,-2)`. The final rows trace its possible
   parents to the smaller flags used below. Each parent entry gives the
   degree, weight, box count, horizontal strip size and number of crossings.
2. [Size five](02-bgg5.js) checks **56** nonempty bidegrees across five
   weights (10, 12, 15, 12 and 7). It verifies zero composition and that the
   two adjacent ranks sum to the middle dimension modulo 10007. Each row
   gives `[r, s, previous dimension, middle dimension, next dimension,
   incoming rank, outgoing rank]`.
3. [Size six](03-bgg6.js) checks **23** nonempty bidegrees, 14 for
   `A = (3,3,-1,-1,-2,-2)` and 9 for `B = (3,3,0,-2,-2,-2)`.
   With $j=r+s-5$, step 1 and the vanishing in negative degrees give
   exactness above $j$. The alternating sum of the dimensions starting
   at $j$ gives the required incoming rank. The script stops as soon as
   it reaches this rank modulo 10007. Rows give
   `[r, s, middle dimension, required incoming rank, columns visited]`.
   Two additional rows have zero middle dimension. For A at (9,9) the
   target is 37,322 in dimension 41,094.

The BGG checks use symmetry to restrict to $r\le s$. A nonzero minor
modulo 10007 gives a rank lower bound over the rationals. The size-five
rank sums and the exact tail in size six make these bounds sufficient.

## Inputs and scope

The argument assumes the root-of-unity hypotheses (odd order $\ell>m$
and $\gcd(\ell,m)=1$), the geometric comparisons in the
[principal](https://arxiv.org/abs/2612.22500) and
[singular](https://arxiv.org/abs/2612.35117) block papers, and the
degree-zero restriction that a nonzero weight must have first coordinate
at least 2 and last coordinate at most −2.

Step 1 uses five previously established degree-two exclusions in sizes
four, five and six. It prints the excluded weights. The 2, 11 and 68
earlier bidegree checks in Appendix B of the singular block paper are
inputs to this calculation. The scripts do not repeat those matrix ranks.
Run the three scripts separately from the atlas publication workflow.
They check the listed cases and do not produce full bigraded tables.
