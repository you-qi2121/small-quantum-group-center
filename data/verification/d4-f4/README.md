# Principal-block computations in D4 and F4

Run `python tools/verify_d4_f4_edges.py` from the repository root. It
enumerates the Weyl group by simple reflections, checks the length
distribution against the product of the exponent polynomials, and checks
the exact table entries and lower bounds in `edges.json`.

## Exact Hodge and Lefschetz entries

Let $X=G/B$, $Y=T^*X$, and $N=\dim X$. Write $Z_{i,j}$ for
$H^i(Y,\wedge^j T_Y)^{-i-j}$, a summand of the principal-block center.
In the Hemelsoet–Voorhaar coefficient-module presentation, the summands
of $M_j^k$ have symmetric degree $j-r+k/2$. At $j=i$ and $k=-2i$,
only $r=0$ survives, and $M_{i-1}^{-2i}=0$. Thus the coefficient
bundle is $\Omega_X^i$. The Schubert cell decomposition gives
$\dim Z_{i,i}=\#\{w\in W:\ell(w)=i\}$, and $G$ acts trivially on
these groups via its connected action on flag-variety cohomology.
Symplectic Lefschetz gives a $G$-equivariant isomorphism
$Z_{i,i}\cong Z_{i,2N-i}$. These are column $j-i=0$ and row
$i+j=2N$ in the atlas.

- **D4.** The pinned Hemelsoet–Voorhaar TeX table has 38 known entries,
  all trivial constituents, with subtotal 644. The two edges supply nine
  further entries totaling 105. The combined table has 47 of 91 entries
  and subtotal 749.
- **F4.** The two edges give 49 of 325 entries. Their subtotal is
  $2|W|-1=2{,}303$, because the edges meet at the one-dimensional
  $(i,j)=(24,24)$ summand.

The verifier also sums lower bounds from Lefschetz injections on each
fixed-$i$ chain. They give at least 1,751 invariant dimensions for D4
using the imported entries, and at least 14,976 for F4 using its edges.

## Interior BGG entries

The direct BGG calculations are in [bgg-cells.json](bgg-cells.json).
The receipt includes a D4 control cell and stores the independently
computed half of each Lefschetz chain. In table coordinates
`(row, column) = ((i+j)/2, (j-i)/2)`, the reflected cell is
`(N - column, N - row)`.

For D4 the BGG calculations finish the column $j-i=2$, using the imported
entries through row $i+j=12$. In row order its dimensions are
$1,4,11,24,42,60,70,68,53,32,15,4$.
For F4 the entries in this column at $i+j=2,4,6,8$ have dimensions
$1,4,9,16$. The catalog also includes their reflected entries.

### Nontrivial $G$-action in D4

The bidegree $(i,j)=(8,12)$ has
$\mathbb C^{63}\oplus\mathfrak{so}_8^{\oplus4}$, of dimension 175.
Both the relation-matrix and substitution constructions computed the
same decomposition. The adjoint highest weight has simple-root
coordinates $(1,2,1,1)$, and the Weyl dimension formula gives 28.
An independent character computation gives dimensions $(0,4,0)$ in
BGG degrees $7,8,9$ for this weight. The multiplicity of four therefore
follows from the chain spaces alone. The Python verifier checks it without Sage.

In bidegree $(7,11)$, the calculation gives
$\mathbb C^{88}\oplus\mathfrak{so}_8^{\oplus6}$, of dimension 256.
Both quotient constructions also agree in $(7,11)$.
Lefschetz symmetry gives the same decomposition in $(7,13)$.
The bidegree $(6,12)$ has $\mathbb C^{95}\oplus\mathfrak{so}_8^{\oplus4}$,
of dimension 207. The 20 known adjoint constituents contribute 560
dimensions in addition to the affine Springer lower bound of 2,401
for the invariant center. Thus the full D4 principal-block center has
dimension at least 2,961.

For D4, the invariant multiplicities in column $j-i=4$ are now known
throughout. In row order they are $1,4,11,24,44,68,88,88,63,32,9$.
The five new trivial-weight computations are in
[bgg-invariants.json](bgg-invariants.json). This receipt gives the
multiplicity of the trivial constituent. The full-dimension table
uses a value only once every highest weight in that cell has been checked.

The larger cells use a sparse quotient projection. The relation
$b+\phi(b)=0$ eliminates each Borel factor $b$ in an exterior
monomial, with the signs from reordering the exterior factors. The
algorithm applies those substitutions until every horizontal factor
is in the chosen complement. The resulting vector is the projection
to the same quotient basis as in the relation-matrix construction.

To replay, check out the [pinned BGG implementation](https://github.com/RikVoorhaar/bgg-cohomology/tree/685452dddd7665b171b0f4274f4fac01b9294df0)
at commit `685452dddd7665b171b0f4274f4fac01b9294df0` and apply
[hv-sage10.patch](hv-sage10.patch). It adapts quotient-column access to
Sage 10 and reduces intermediate storage. The BGG maps and the ranks of
the resulting differentials are computed over characteristic zero. The patch follows the upstream GPLv3 license.

From the patched BGG checkout, with SageMath 10.1, Python 3.11,
NumPy 1.26, Cython 0.29, IPython and tqdm available, run the following.
Replace `/path/to/atlas` with the atlas checkout path.

~~~sh
sage -python -c "import sys,runpy; sys.modules['pythran']=None; runpy.run_path('setup.py',run_name='__main__')" build_ext --inplace
PYTHONPATH="$PWD" sage -python /path/to/atlas/data/verification/d4-f4/replay_bgg.py
~~~

Catalog validation combines the saved BGG receipt with the recomputed
edges and verifies the reflected entries and subtotals. Replaying BGG is
a separate command.

## Further D4 cells

The exact dimensions in the entire column $j-i=4$, in row order, are
$1,4,11,24,44,68,88,256,175,32,9$. The two new cells in this
column, $(5,9)$ and $(6,10)$, have only trivial constituents. The
entries at $(1,7)$, $(0,8)$ and $(0,10)$ have respective dimensions
$4,1,1$ and also have only trivial constituents.

The [nontrivial-weight vanishing receipt](d4-nontrivial-vanishing.json)
records the cells where all nontrivial constituents vanish and the
multiplicity of the trivial constituent is still unknown.

The [quotient weight-space implementation](d4_weight_bgg.py) builds
the required weight spaces directly. It applies the Borel-action
substitutions after each root operator, and computes the required
BGG edge operators by exact division in PBW order. For a modular
rank check, reduction modulo 1,000,003 gives a lower bound on each
characteristic-zero rank and hence an upper bound on cohomology.
If this upper bound matches a known lower bound from Lefschetz
injectivity or a saved exact invariant multiplicity, both ranks
are determined. In particular a zero upper bound proves vanishing.
The Python verifier independently regenerates the candidate highest
weights and the three neighboring chain dimensions from the
quotient's character, and checks the rank-trace arithmetic.
Use the Sage replay for the differentials and their ranks.

## Higher-weight-space continuation

The invariant in bidegree $(0,12)$ is one-dimensional. Its degree-zero
BGG term for the trivial representation has dimension 131,100, and
the outgoing rank modulo 1,000,003 is 131,099. This gives a
characteristic-zero upper bound of one, attained by the sixth power
of the symplectic bivector. All 15 other candidate highest weights
vanish. Together with the earlier entries and Lefschetz symmetry,
this completes the $i=0$ family.

The cell $(5,11)$ is $\mathbb C^{72}$. The incoming BGG rank at the
trivial weight is 1,957, and the outgoing rank after taking a
complement to the incoming image is 4,617 over $\mathbb Q$. The
middle chain space has dimension 6,646. The other candidate highest
weights vanish.

The [incoming rank profile](d4-incoming-ranks.json) gives the exact
incoming rank for every candidate weight in all remaining
representative cells. For fixed $(j,k)$ at a center cell, the lower
BGG degrees contribute to negative Hochschild degrees. They vanish
by the Hochschild comparison and its direct-sum decomposition
(Hemelsoet–Voorhaar, Theorem 2.5 and formula (1)). Consequently the
incoming rank is the alternating sum of the chain dimensions
through degree $i-1$. Modular pivot rows of the incoming
differential can then be checked against this rank. The remaining
coordinate vectors give a complement to its image over $\mathbb Q$,
so restricting the outgoing matrix to this complement preserves
its rank.

The faster replay uses SciPy sparse products with explicit
overflow bounds and the included C++17 elimination helper. From the
atlas checkout, with the patched BGG package on the Python path,
run the following commands.

~~~sh
c++ -std=c++17 -O3 data/verification/d4-f4/d4_elimination.cpp \
  -o data/verification/d4-f4/d4_elimination
sage -python data/verification/d4-f4/d4_native_bgg.py --weight 0,0,0,0 --modular-bounds . 6,6
sage -python data/verification/d4-f4/d4_quotient_rank.py --weight 0,0,0,0 --modular-bounds . 8,3
~~~

The evidence in the catalog records the exact ranks and modular
equalities. The full Sage replay remains available independently of
the compiled helper.

## Affine Springer lower bounds

The principal-block affine Springer subalgebra of the invariant center
has dimension $(h+1)^4$ in each type, yielding
$\dim Z_0^G \ge 2{,}401$ for D4 and $\dim Z_0^G \ge 28{,}561$ for F4.
These bounds use the affine Springer embedding and the regular-block
case of the dimension computation. We use the hypotheses shared by the
BGG and affine Springer references. The root order $\ell$ is odd, greater
than $h$, and coprime to the Cartan determinant, $h$ and $h+1$.
Equality with the full invariant center is the content of the affine
Springer comparison conjecture. The full dimensions and the remaining
bigraded constituents are undetermined in these records.

## Sources

- [Hemelsoet–Voorhaar, §§2.1 and 2.3](https://arxiv.org/abs/2104.05113),
  for the comparison, Lefschetz symmetry and the coefficient modules.
- [Pinned D4 table](https://github.com/RikVoorhaar/bgg-cohomology/blob/685452dddd7665b171b0f4274f4fac01b9294df0/computations/tables/D4-s0-%5B%5D.tex).
- [Bezrukavnikov–Boixeda Alvarez–Shan–Vasserot](https://arxiv.org/abs/2205.05951)
  and [Hemelsoet–Kivinen–Lachowska, Theorem 1.2 and §3](https://arxiv.org/html/2205.09700v3),
  for the embedding and regular-block dimension.
