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
The 16 known adjoint constituents contribute 448 dimensions in
addition to the affine Springer lower bound of 2,401 for the invariant
center. Thus the full D4 principal-block center has dimension at least
2,849.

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
