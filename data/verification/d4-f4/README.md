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

## Completed D4 table

All 91 D4 entries now follow from the rank certificates and Lefschetz symmetry.
The five final local rank equalities and the last invariant multiplicity are
listed below, with table coordinates $r=(i+j)/2$ and $c=(j-i)/2$.

| $(r,c)$ | $(i,j)$ | Trivial multiplicity | Lower bound used |
|---|---|---:|---|
| $(5,4)$ | $(1,9)$ | 4 | Lefschetz injection |
| $(6,4)$ | $(2,10)$ | 11 | Lefschetz injection |
| $(6,5)$ | $(1,11)$ | 4 | Lefschetz injection |
| $(7,4)$ | $(3,11)$ | 24 | Lefschetz injection |
| $(7,5)$ | $(2,12)$ | 11 | Lefschetz injection |
| $(8,4)$ | $(4,12)$ | 45 | Affine Springer bound on the sum |

The last trivial-weight cochain space has dimension $21{,}198$, with exact
incoming rank $6{,}442$ and modular outgoing rank $14{,}711$. Its cohomology
therefore has dimension at most 45. All other cells contribute exactly
$2{,}356$ invariants. The affine Springer invariant subalgebra has dimension
$2{,}401$, so the upper bound of 45 is attained. The completed principal
block is $mathbb C^{2401}oplusmathfrak{so}_8^{oplus20}$ of dimension $2{,}961$.

The new rank calculations use sparse elimination and dense rank on a
finite-field linear combination of the remaining rows. Such a row
projection gives a certified lower bound on the rank of the original
matrix. For the largest D4 cells, the calculation uses the diagram
automorphism group $S_3$. The replay checks the group relations and exact
equivariance of each integral differential. It then splits the reduced
matrices over $mathbb F_{127}$ and counts the standard sector twice.
The saved BGG receipt records both the total ranks and the sector ranks.
The Python catalog verifier checks their arithmetic and independently
computes the chain dimensions from the D4 root system.

The scripts below can be replayed in a scratch copy with the patched BGG
environment described above. The modular helper uses FFLAS-FFPACK, Givaro,
GMP and OpenBLAS. Assemble the sparse matrices before running the symmetry
split. Run the scripts from the atlas root.

~~~sh
d4_dir=data/verification/d4-f4
c++ -std=c++17 -O3 "$d4_dir/sketch_rank.cpp"   -lopenblas -lgivaro -lgmpxx -lgmp -o /tmp/d4-sketch-rank
sage -python "$d4_dir/compact_bgg.py" . --assemble-only 8,4 6,4 6,5 7,5
sage -python "$d4_dir/triality_bgg.py" 8,4 6,4 6,5 7,5
sage -python "$d4_dir/rank_sectors.py" . --binary /tmp/d4-sketch-rank   8,4 6,4 6,5 7,5
~~~

For an unsplit modular replay, `compact_bgg.py` takes the same binary
via `--binary`. The completed catalog verifier combines the upper bound
for $(4,12)$ with the lower bound on the total invariant dimension.

## F4 little adjoint and adjoint constituents

In F4 the dominant short and long roots have simple-root coordinates
$(1,2,3,2)$ and $(2,3,4,2)$. Their representations have dimensions 26
and 52. One complete cell at $(i,j)=(20,24)$ is
$\mathbb C^{65}\oplus L(1,2,3,2)^{\oplus 2}$, of dimension 117.
The little-adjoint BGG term has adjacent dimensions $(0,2,0)$.
For the trivial weight the middle term has dimension 246, the
incoming rank is 86, and the outgoing rank is 95 over $\mathbb Q$. The cell at $(19,23)$
and its reflection at $(19,25)$ are both
$\mathbb C^{108}\oplus L(1,2,3,2)^{\oplus 8}$.

The [F4 weight receipt](f4-weight-ranks.json) includes exact
multiplicities and lower bounds in additional cells. For example,
the little adjoint has multiplicity two at $(18,20)$ and eight at
$(17,19)$ and $(19,23)$. The adjoint has multiplicities eight at $(16,20)$, two at $(17,21)$,
and seventeen at $(17,23)$. In the last case the middle BGG term
has dimension 98, the incoming rank is 51, and the outgoing rank over
$\mathbb Q$ is 30.
Lefschetz injection and reflection propagate these lower bounds on each
fixed-$i$ chain. Highest-weight multiplicities for a partially checked
cell give a lower bound on its dimension.

For the full first cell, replay the quotient calculation after
building the helper and patched Sage package above.

~~~sh
sage -python data/verification/d4-f4/replay_rank_four_weights.py F4 22,2 --check
~~~

The Python catalog verifier independently computes the F4 weight
characters and BGG chain dimensions from the root system, checks rank
arithmetic, and checks all candidate weights for each fully recorded
cell. The exact differential rank computations are in the Sage replay.

### Further F4 cells

Write $S=L(1,2,3,2)$ for the little adjoint and $A=L(2,3,4,2)$ for the
adjoint. The midpoint $Z_{18,24}$ is
$\mathbb C^{174}\oplus S^{\oplus34}\oplus A^{\oplus4}$, of dimension
$1266$. The adjoint term follows from chain dimensions and the other
two multiplicities follow from the outgoing ranks 2809 and 36.
The cell $Z_{18,22}$ and its reflection are
$\mathbb C^{160}\oplus S^{\oplus20}$. The cell $(17,21)$ and its
reflection $(17,27)$ are $\mathbb C^{216}\oplus S^{\oplus40}\oplus A^{\oplus2}$.
The trivial-weight BGG ranks at $(17,21)$ are 3059 and 4789 in a
middle term of dimension 8064. At $(16,20)$ the candidate weights
$(2,4,6,3)$ and $(2,4,6,4)$ vanish by outgoing ranks 4 and 2,
respectively. The cells $(17,23)$ and $(17,25)$ have dimension $3000$ and
decomposition $\mathbb C^{244}\oplus S^{\oplus72}\oplus A^{\oplus17}$.
The trivial-weight term at $(17,23)$ has dimension $19{,}322$, with
incoming rank $7{,}326$ and outgoing rational rank $11{,}752$.
The two additional candidate highest weights, $(2,4,6,3)$ and
$(2,4,6,4)$, vanish. All entries with $i\ge17$ are now determined.

The cells $(0,4)$ and $(1,5)$ have trivial multiplicities one and four,
respectively, with all nontrivial candidates vanishing. Their Lefschetz
reflections are $(0,44)$ and $(1,43)$. The outgoing trivial-weight rank
at $(1,5)$ is $63{,}156$, with middle dimension $86{,}924$ and incoming
rank $23{,}764$. The nontrivial candidates at $(0,6)$ and $(2,6)$
vanish. Their trivial multiplicities are open.

The cells $(0,2)$, $(1,3)$, $(2,4)$ and $(3,5)$ have trivial
multiplicities $1$, $4$, $9$ and $16$ respectively. The outgoing
trivial-weight ranks are $91$, $474$, $1{,}308$ and $2{,}596$.
In each case the little adjoint is the sole nontrivial candidate
and its multiplicity is zero. This gives the same decompositions
at $(0,46)$, $(1,45)$, $(2,44)$ and $(3,43)$ by reflection.

The cells $(6,8)$ and $(6,40)$ are $\mathbb C^{58}$. At $(6,8)$
the middle trivial-weight term has dimension $12{,}311$, with incoming
rank $4{,}589$ and outgoing rational rank $7{,}664$. The little-adjoint
multiplicity is zero by the rank calculation $150-26-124=0$.

At $(3,7)$ the adjoint and the candidates $(2,4,6,3)$, $(2,4,6,4)$
and $(3,5,7,4)$ vanish. The outgoing rational ranks are $4{,}051$,
$437$, $111$ and $5$, respectively. For the little adjoint the
middle term has dimension $27{,}903$ and incoming rank
$8{,}474$. The outgoing rank modulo $127$ is $19{,}429$,
which attains the upper bound given by the chain. The outgoing rational
rank is therefore $19{,}429$. Thus $(3,7)$ and $(3,41)$ are entirely
trivial as F4 representations, with their common dimension still open.

The little-adjoint rank can be replayed from the saved sparse matrix
using the modular helper compiled above.

~~~sh
gzip -dc f4-outgoing-53534-27903.txt.gz | BGG_MODULAR_TARGET=19429 /tmp/d4-sketch-rank 127
~~~

The candidate $(3,6,9,5)$ at $(14,20)$ vanishes by outgoing rank
$3$. The candidates $(3,6,8,4)$ at $(15,21)$ and $(3,5,7,4)$ at
$(16,22)$ both vanish by outgoing rank $4$. Each has zero incoming
rank. At $(16,22)$ the candidates $(2,4,6,3)$ and $(2,4,6,4)$ also
vanish. Their outgoing ranks are $47$ and $34$, respectively.

At $(16,18)$ and $(16,30)$ the decomposition is
$\mathbb C^{182}\oplus S^{\oplus18}$, of dimension $650$.
For the trivial representation the middle BGG term has dimension
$2{,}160$, with incoming rank $776$ and outgoing rational rank
$1{,}202$. At $(4,8)$ the candidate $(3,5,7,4)$ vanishes by outgoing
rank $8$ and zero incoming rank.

At $(15,17)$ and $(15,31)$ the decomposition is
$\mathbb C^{204}\oplus S^{\oplus28}$, of dimension $932$.
The trivial and little-adjoint multiplicities are $3{,}516-1{,}279-2{,}033$
and $59-13-18$, respectively. At $(16,20)$ and $(16,28)$ the
nontrivial part is $S^{\oplus65}\oplus A^{\oplus8}$, from
$724-223-436$ and $90-44-38$. Their trivial multiplicity is open.
At $(7,9)$ the little adjoint vanishes by outgoing rank $146$
and incoming rank $30$. At $(14,18)$ the candidate $(2,4,6,4)$ vanishes
by outgoing rank $29$ and incoming rank $2$.

At $(16,22)$ and $(16,26)$ the adjoint has multiplicity $32$,
from $623-261-330$. At $(15,21)$ the candidate $(3,5,7,4)$ vanishes
by outgoing rank $20$ and incoming rank $5$.

The midpoint $(16,24)$ contains one copy of the $273$-dimensional
representation $L(2,4,6,3)$, with Dynkin labels $(0,0,1,0)$. Its
middle term has dimension $130$, with incoming rank $33$ and
outgoing rational rank $96$. The adjoint has multiplicity $52$,
from $1{,}095-450-593$. The little adjoint has multiplicity $131$,
from $5{,}503-1{,}823-3{,}549$. The candidates $(3,5,7,4)$ and
$(2,4,6,4)$ vanish by outgoing ranks $8$ and $72$, respectively.
Thus the nontrivial part at the midpoint is
$S^{\oplus131}\oplus A^{\oplus52}\oplus L(2,4,6,3)$.
Only its trivial multiplicity remains open.

The weight $(2,4,6,3)$ is the third fundamental weight $\omega_3$.
There is a natural realization
\[
\Lambda^2 S \cong A\oplus L(\omega_3).
\]
Indeed, $S=L(\omega_4)$ has the invariant quadratic form on the
traceless Albert algebra, so its exterior square is $\mathfrak{so}(S)$
and contains the image of $\mathfrak f_4$. If $v$ is a highest-weight
vector of $S$, then $v\wedge f_4v$ generates the summand of highest
weight $2\omega_4-\alpha_4=\omega_3$. The dimensions $52$ and $273$
sum to $\binom{26}{2}$.

The symplectic $\mathfrak{sl}_2$ acts separately on each fixed-$i$
chain, with Cartan weight $j-24$. If $m_{i,j}$ is the multiplicity
of $L(\omega_3)$, the number of irreducible Lefschetz strings
starting at $j\le24$ is $m_{i,j}-m_{i,j-2}$, with an out-of-range
multiplicity interpreted as zero. Such strings run from $j$ to $48-j$
in steps of two. At $i=16$, the vanishing at $j=22$ and the single
copy at $j=24$ give a one-dimensional Lefschetz string supported
only at the midpoint.

At $(16,22)$ and $(16,26)$ the little adjoint has multiplicity
$113$, from $3{,}399-1{,}113-2{,}173$. This completes the nontrivial
part of the fixed-$i=16$ chain. Write $V_d$ for the irreducible
Lefschetz $\mathfrak{sl}_2$-module of highest weight $d$. The three
multiplicity spaces along this chain are

| $F_4$ module | Lefschetz multiplicity space |
| --- | --- |
| $S$ | $V_6^{\oplus18}\oplus V_4^{\oplus47}\oplus V_2^{\oplus48}\oplus V_0^{\oplus18}$ |
| $A$ | $V_4^{\oplus8}\oplus V_2^{\oplus24}\oplus V_0^{\oplus20}$ |
| $L(\omega_3)$ | $V_0$ |

At $i=15$, the $273$ vanishes at $j=19$ and $j=21$, by outgoing
ranks $22$ and $276$. At $j=23$ its multiplicity is four, from
$1{,}163-328-831$. The full multiplicity space on this chain is
therefore $V_1^{\oplus4}$, supported at $j=23,25$. Along with the
midpoint at $i=16$, these strings account for nine copies of the
$273$. The five other candidates at $(15,23)$ beyond the little
adjoint, adjoint, and $273$ vanish. Their weights and outgoing
ranks are $(4,6,8,4)$ with rank $2$, $(3,6,9,5)$ with rank $2$,
$(3,6,8,4)$ with rank $10$, $(3,5,7,4)$ with rank $79$, and
$(2,4,6,4)$ with rank $546$.

At $(15,19)$ and $(15,29)$ the nontrivial part is
$S^{\oplus88}\oplus A^{\oplus9}$. The little-adjoint multiplicity is
$1{,}959-609-1{,}262$ and the adjoint multiplicity is $275-112-154$.
Compared with $(15,17)$, this adds $60$ little-adjoint strings and
nine adjoint strings of type $V_5$, supported at $j=19,21,23,25,27,29$
for $i=15$. The trivial multiplicity at $(15,19)$ is open.
At $(13,17)$ the $273$ vanishes by outgoing rank $171$ and incoming
rank $23$.

At $(15,21)$ the remaining higher candidate $L(2,4,6,4)$
vanishes by outgoing rank $173$ and incoming rank $41$. Thus the
only possible nontrivial summands at $(15,21)$ and $(15,27)$ are
the little adjoint and adjoint.

At $(14,20)$ the candidates $L(3,6,8,4)$ and $L(3,5,7,4)$ vanish
by outgoing ranks $27$ and $88$. Together with the earlier vanishing
of $L(3,6,9,5)$, this excludes all candidates above dimension $324$
at this cell and, by Lefschetz, at $j\le20$ and $j\ge28$ for $i=14$.

The following outgoing ranks exhaust the available ranks for the
indicated weights.

| Bidegree | Highest weights in simple-root coordinates | Outgoing ranks in the same order |
| --- | --- | --- |
| $(14,22)$ | $(4,7,10,6)$, $(4,7,10,5)$, $(4,6,8,4)$, $(3,6,9,6)$, $(3,6,9,5)$ | $1,2,29,15,50$ |
| $(14,24)$ | $(4,7,10,6)$, $(4,7,10,5)$, $(3,6,9,6)$, $(4,6,8,4)$, $(3,6,9,5)$, $(3,6,8,4)$ | $3,5,38,69,94,268$ |

The midpoint vanishing excludes its six weights from the
entire fixed-$i=14$ chain.

The next lower chain has these exact vanishing checks.

| Bidegree | Highest weights in simple-root coordinates | Outgoing ranks in the same order |
| --- | --- | --- |
| $(13,17)$ | $(2,4,6,4)$ | $60$ |
| $(13,19)$ | $(4,6,8,4)$, $(3,6,9,6)$, $(3,6,9,5)$, $(3,6,8,4)$ | $2,3,13,106$ |
| $(13,21)$ | $(4,8,11,6)$, $(4,7,10,6)$, $(4,7,10,5)$ | $3,5,29$ |
| $(13,23)$ | $(4,8,11,6)$ | $14$ |

The $324$ and $273$ vanish at $(13,17)$, leaving the adjoint and
little adjoint as its only possible nontrivial summands.
Here $j=23,25$ are the two central degrees. The vanishing of the
$19{,}278$-dimensional $L(4,8,11,6)$ at $(13,23)$ excludes it
from the entire $i=13$ chain by Lefschetz.

At $(12,14)$ the little adjoint has multiplicity $18$, from
$179-34-127$. The only remaining multiplicity at this cell and its
reflection $(12,34)$ is the trivial one. The $i=12$ diagonal
has trivial $F_4$ action, so the $18$ little-adjoint copies at
$j=14$ start exactly $18$ Lefschetz strings of type $V_{10}$.
They contribute $18$ copies at each of $j=14,16,\ldots,34$.
At $(11,13)$ the little adjoint has multiplicity $8$, from
$200-35-157$. These give eight strings of type $V_{11}$, with
eight copies at each of $j=13,15,\ldots,35$ for $i=11$.
The trivial multiplicity at $(11,13)$ and its reflection $(11,35)$
is open.

The cells $(14,16)$ and $(14,32)$ are fully determined:
\[
Z_{14,16}\cong Z_{14,32}\cong\mathbb C^{215}\oplus S^{\oplus32}.
\]
Their common dimension is $1{,}047$. The trivial term has middle
dimension $5{,}392$, incoming rank $1{,}936$, and outgoing rational
rank $3{,}241$. A second computation used the projection of the
incoming image onto the last unresolved $32$-dimensional source
summand. That projection has rank $29$, so the outgoing image is
spanned by the other source summands and a $3$-dimensional
complement. The matrix on that smaller domain gives the same rank.

The $273$-dimensional $L(2,4,6,3)$ vanishes at $(14,20)$ and
$(14,28)$. Its middle term has dimension $1{,}578$ and its incoming
rank is $356$, so its outgoing rank is at most $1{,}222$. For the
outgoing matrix $D$ over $\mathbb F_{1000003}$, omit the rows
in the targets of the unassembled blocks to obtain $I$, and omit
the columns in their sources to obtain $J$. The three ranks are
\[
 \operatorname{rank}D_{I,*}=1{,}207,\qquad
 \operatorname{rank}D_{*,J}=1{,}220,\qquad
 \operatorname{rank}D_{I,J}=1{,}205.
\]
The image of $D_{*,J}$ meets the kernel of projection to $I$ in
dimension $1{,}220-1{,}205$. Thus the full modular rank is at least
$1{,}207+1{,}220-1{,}205=1{,}222$, and the rational rank is exactly
$1{,}222$. This also excludes the $273$ at $j\le 20$ and $j\ge 28$
for $i=14$. The same cells $(14,20)$ and $(14,28)$ also have zero
multiplicity of the $324$-dimensional $L(2,4,6,4)$, from
$876-169-707=0$. Thus the nontrivial constituents there can only
be the little adjoint and adjoint.

At $(13,23)$ the $10{,}829$-dimensional $L(4,7,10,6)$ vanishes
by outgoing rank $47$ and incoming rank $8$. Lefschetz excludes
this weight from the entire $i=13$ chain.

The targeted replay uses the Euler calculation in negative Hochschild
degrees to get the exact incoming rank. It reconstructs only the
required outgoing BGG operators, choosing Bruhat diamonds with smaller
PBW degrees, and calculates the outgoing rank over $\mathbb Q$ from an integer matrix.
With the same patched Sage environment and compiled helper as above:

~~~sh
sage -python data/verification/d4-f4/replay_f4_targeted.py \
  1,1 2,1 3,1 4,1 5,1 7,1 18,1 19,2 20,2 21,3
sage -python data/verification/d4-f4/replay_f4_targeted.py \
  20,3,2,3,4,2 20,3,2,4,6,3 20,3,2,4,6,4
sage -python data/verification/d4-f4/replay_f4_targeted.py \
  5,2,2,3,4,2 5,2,2,4,6,3 5,2,2,4,6,4 5,2,3,5,7,4
sage -python data/verification/d4-f4/replay_f4_targeted.py \
  17,3,3,6,9,5 18,3,3,6,8,4 19,3,3,5,7,4 19,3,2,4,6,3 19,3,2,4,6,4
~~~

Each argument uses table coordinates. Append a four-coordinate highest
weight to replay just that weight. The optional `--fast-pbw` flag
computes the same maps using cached exact PBW normal ordering and checks
that the remainder in each Bruhat-diamond division is zero. The
`--weight-vectors` flag evaluates those maps on sparse weight vectors,
reusing the symmetric and exterior factor actions. The optional
`--partition-plan` flag uses Kostant partition counts to estimate
the size of the PBW products when selecting Bruhat diamonds.
This flag uses the same exact division as `--fast-pbw`.

~~~sh
sage -python data/verification/d4-f4/replay_f4_targeted.py --fast-pbw --weight-vectors \
  17,1,0,0,0,0 6,2,3,5,7,4 16,1,1,2,3,2 18,2,1,2,3,2 \
  8,1,1,2,3,2 16,2,2,4,6,4 20,4,3,5,7,4 20,4,2,4,6,4 20,4,2,4,6,3 \
  19,3,2,3,4,2 18,3,3,5,7,4 20,4,2,3,4,2 20,4,1,2,3,2 16,1,0,0,0,0
~~~

For the new Lefschetz strings, replay these weights in table coordinates.

~~~sh
sage -python data/verification/d4-f4/replay_f4_targeted.py --fast-pbw --weight-vectors \
  17,2,2,4,6,3 18,3,2,4,6,3 19,4,2,4,6,3 19,3,1,2,3,2 17,2,2,3,4,2 \
  17,2,1,2,3,2 15,2,2,4,6,3
sage -python data/verification/d4-f4/replay_f4_targeted.py --fast-pbw --weight-vectors \
  19,4,4,6,8,4 19,4,3,6,9,5 19,4,3,6,8,4 19,4,3,5,7,4 19,4,2,4,6,4
~~~

For the $i=14$ and $i=15$ exclusions, run

~~~sh
sage -python data/verification/d4-f4/replay_f4_targeted.py --fast-pbw --weight-vectors \
  18,3,2,4,6,4 17,3,3,6,8,4 17,3,3,5,7,4 \
  18,4,4,7,10,6 18,4,4,7,10,5 18,4,4,6,8,4 18,4,3,6,9,6 18,4,3,6,9,5 \
  19,5,4,7,10,6 19,5,4,7,10,5 19,5,3,6,9,6 19,5,4,6,8,4 19,5,3,6,9,5 19,5,3,6,8,4
~~~

For the $i=13$ exclusions, run

~~~sh
sage -python data/verification/d4-f4/replay_f4_targeted.py --partition-plan --weight-vectors \
  15,2,2,4,6,4 16,3,4,6,8,4 16,3,3,6,9,6 16,3,3,6,9,5 16,3,3,6,8,4 \
  17,4,4,8,11,6 17,4,4,7,10,6 17,4,4,7,10,5 18,5,4,8,11,6
~~~

To replay the little-adjoint multiplicities at $(11,13)$ and $(12,14)$, run

~~~sh
sage -python data/verification/d4-f4/replay_f4_targeted.py --partition-plan --weight-vectors 12,1,1,2,3,2 13,1,1,2,3,2
~~~

For the three exclusions and the trivial multiplicity at $(14,16)$,
replay the entire outgoing differentials.

~~~sh
sage -python data/verification/d4-f4/replay_f4_targeted.py --partition-plan --weight-vectors \
  17,3,2,4,6,3 17,3,2,4,6,4 18,5,4,7,10,6 15,1,0,0,0,0
~~~

At $(14,18)$, the adjoint $L(2,3,4,2)$ has multiplicity four.
The middle BGG term has dimension $657$. The incoming rank is $220$
and the outgoing matrix has rank $433$ over $\mathbb Q$. Reduction
of the outgoing matrix modulo $1{,}000{,}003$ also has rank $433$.
Lefschetz reflection gives multiplicity four at $(14,30)$, and
injectivity gives at least four adjoint copies in every intervening
even $j$. This adds $7\cdot4\cdot52=1{,}456$ to the lower bound
for the dimension of the principal-block center.

The saved rank receipt is distinct from a fresh numerical replay.

## Affine Springer lower bounds

The principal-block affine Springer subalgebra of the invariant center
has dimension $(h+1)^4$ in each type, yielding
$\dim Z_0^G \ge 2{,}401$ for D4 and $\dim Z_0^G \ge 28{,}561$ for F4.
These bounds use the affine Springer embedding and the regular-block
case of the dimension computation. We use the hypotheses shared by the
BGG and affine Springer references. The root order $\ell$ is odd, greater
than $h$, and coprime to the Cartan determinant, $h$ and $h+1$.
The completed D4 computation attains the affine Springer bound, which
identifies its principal-block invariant center with the embedded
subalgebra as algebras under these hypotheses. The F4 record remains
partial.

## Sources

- [Hemelsoet–Voorhaar, §§2.1 and 2.3](https://arxiv.org/abs/2104.05113),
  for the comparison, Lefschetz symmetry and the coefficient modules.
- [Lachowska–Qi, Theorem 4.3 and Corollary 4.4](https://users.math.yale.edu/~yq64/sl3center.pdf#page=34),
  for the Lefschetz \(\mathfrak{sl}_2\) action.
- [Slansky, Tables 44 and 45](https://web2.ph.utexas.edu/~vadim/Classes/2004f/Slansky.pdf#page=107),
  for the fundamental \(F_4\) dimensions and the tensor square of the 26.
- [Pinned D4 table](https://github.com/RikVoorhaar/bgg-cohomology/blob/685452dddd7665b171b0f4274f4fac01b9294df0/computations/tables/D4-s0-%5B%5D.tex).
- [Bezrukavnikov–Boixeda Alvarez–Shan–Vasserot](https://arxiv.org/abs/2205.05951)
  and [Hemelsoet–Kivinen–Lachowska, Theorem 1.2 and §3](https://arxiv.org/html/2205.09700v3),
  for the embedding and regular-block dimension.
