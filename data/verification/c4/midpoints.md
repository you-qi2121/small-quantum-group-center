# Completing the C₄ table

The [three multiplicity tables](cartan-multiplicities.json) fix a subrepresentation of total dimension 24,624. The task is to exclude additional highest weights. The following argument uses the geometric and graded comparisons in the [calculation](README.md), including the minimal parabolic comparison for the Weyl sign restriction.

## Why five positions suffice

Fix the sheaf degree $i=r-c$ and write $j=r+c$. Equivariant symplectic Lefschetz gives injections along $(r,c)\mapsto(r+1,c+1)$ for $j<16$, and reflection $(r,c)\mapsto(16-c,16-r)$ preserves the entire representation. Thus any additional highest weight below the midpoint must also occur at the last position with $j\le16$. For odd $i$ this position has $j=15$. The reflected position has $j=17$.

The last 25 unknown totals were on five lines. The third column below counts positions that were previously open. The fourth counts remaining candidates at the indicated position after removing the trivial module, the two fundamental modules already tabulated, and the adjoint.

| $i$ | Last position with $j\le16$ | Entries | Candidates | BGG checks | Dimension of each new cell on the line |
|---:|---:|---:|---:|---:|---:|
| 0 | (8,8) | 7 | 30 | 0 | 1 |
| 1 | (8,7) | 6 | 23 | 18 | 4 |
| 2 | (9,7) | 5 | 19 | 17 | 10 |
| 3 | (9,6) | 4 | 15 | 13 | 20 |
| 4 | (10,6) | 3 | 14 | 12 | 35 |

The [diagonal theorem](sign.md) handles every candidate at $i=0$. For positive $i$ the [315](c4_315.md) and [308](c4_308.md) calculations exclude two more weights. At $i=1$ the [Weyl sign argument](sign.md) further excludes the two distinct 594-dimensional representations and the 330-dimensional representation. Thus only 60 of the 101 candidates require new BGG rank computations. These are the scopes `midpoint` and `sign` in the [rank file](differential-ranks.json).

For these 60 weights the kernel of the outgoing map equals the image of the incoming map. The original three tables therefore give the entire decomposition at the midpoints. Equivariant injectivity excludes other weights at earlier positions as well. The numerical multiplicities at earlier positions are read from the three complete tables, since injectivity alone gives only upper bounds. All 25 cells are trivial as $G$-modules and their dimensions sum to

$$
7+6\cdot4+5\cdot10+4\cdot20+3\cdot35=266.
$$

## Certifying zero cohomology

Let $A,B$ be the incoming and outgoing integral BGG matrices at a given weight, with middle dimension $m$. Negative Hochschild vanishing gives the rank $a$ of $A$ over the rationals by alternating the preceding chain dimensions. Since $BA=0$ in the BGG complex, $\operatorname{rank}_{\mathbb Q}B\le m-a$. A nonzero minor of size $m-a$ modulo the prime 65521 proves the reverse inequality in characteristic zero. There is no assumption about equality of ranks for arbitrary reductions.

For example, the weight $(3,4,4,2)$ at $(9,7)$ has adjacent chain dimensions 12,660, 62,694 and 275,823. The ranks are 10,866 and 51,828. Their sum is 62,694. The input weight is in simple-root coordinates, which distinguish this 594-dimensional representation from $(2,4,6,4)$.

The [Python driver](../../../tools/c4_sparse.py) uses the same integral root action, monomial bases, Bruhat signs and PBW operators as the [rational replay](../../../tools/c4_bgg.py). The [C# helper](../../../tools/c4_sparse.cs) evaluates the action with checked integer coefficients. The two exterior subsets occupy 16 bits each and each symmetric exponent occupies four bits. An exponent is bounded by the column index, at most eight. Only index packing and hashing use wrapping arithmetic.

The helper first reduces the columns of $A$ modulo the prime and verifies that the rank reaches $a$. It deletes from $B$ the columns indexed by the pivot coordinates of $A$, then seeks $m-a$ independent rows on the remaining columns. Column restriction cannot increase rank. The grading and row lengths affect the order of elimination only. A row requiring too many reductions in a pass is postponed. Only a nonzero pivot contributes to the count. Normalized pivot rows may be shortened by subtracting other pivot rows. Failure to achieve the bound is inconclusive and stops verification.

## Running the checks

Run `python tools/c4_bgg.py 9 7` for one position or `python tools/verify_c4.py` for the full calculation. The native helper is compiled from source in a temporary directory, with checked arithmetic and no third-party dependencies. When a compiler is unavailable the program falls back to rational elimination. Set `C4_RATIONAL=1` to request that path explicitly. It can take considerably longer on the largest complexes. The earlier 294 complexes retain their integral composition checks and rational elimination.
