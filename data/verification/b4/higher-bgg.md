# Higher BGG calculations for the B₄ principal block

All 153 entries of the B₄ principal block are determined under the graded Cartan comparison. Its dimension is 13,122, with 6,561 trivial summands, 625 copies of the 9-dimensional vector representation and 26 copies of the 36-dimensional adjoint. See the [two Cartan multiplicity tables](cartan.md). The [additional calculations](README.md#columns-four-and-five) extend the 37 calculations below.

## Multiplicities

V is the 9-dimensional vector representation and A is the 36-dimensional adjoint representation.
Their highest weights in simple-root coordinates are (1,1,1,1) and (1,2,2,2).
The table lists multiplicities. All other nontrivial multiplicities vanish in the displayed cells.
Reflection sends (a,b) to
(16−b,16−a) and preserves the decomposition. Each midpoint is counted once.

| Atlas (a,b) | Sheaf (i,j) | Trivial | V | A | Dimension |
|---|---|---:|---:|---:|---:|
| (2,1) | (1,3) | 4 | 0 | 0 | 4 |
| (3,1) | (2,4) | 10 | 0 | 0 | 10 |
| (4,1) | (3,5) | 20 | 0 | 0 | 20 |
| (5,1) | (4,6) | 34 | 0 | 0 | 34 |
| (6,1) | (5,7) | 52 | 0 | 0 | 52 |
| (7,1) | (6,8) | 73 | 1 | 0 | 82 |
| (8,1) | (7,9) | 92 | 4 | 0 | 128 |
| (9,1) | (8,10) | 103 | 9 | 0 | 184 |
| (10,1) | (9,11) | 104 | 12 | 0 | 212 |
| (11,1) | (10,12) | 94 | 11 | 0 | 193 |
| (12,1) | (11,13) | 76 | 8 | 0 | 148 |
| (13,1) | (12,14) | 54 | 3 | 0 | 81 |
| (14,1) | (13,15) | 32 | 0 | 0 | 32 |
| (15,1) | (14,16) | 15 | 0 | 0 | 15 |
| (4,2) | (2,6) | 10 | 0 | 0 | 10 |
| (5,2) | (3,7) | 20 | 0 | 0 | 20 |
| (6,2) | (4,8) | 35 | 0 | 0 | 35 |
| (7,2) | (5,9) | 56 | 0 | 0 | 56 |
| (8,2) | (6,10) | 82 | 1 | 0 | 91 |
| (9,2) | (7,11) | 108 | 8 | 0 | 180 |
| (10,2) | (8,12) | 128 | 22 | 0 | 326 |
| (11,2) | (9,13) | 136 | 32 | 3 | 532 |
| (12,2) | (10,14) | 127 | 32 | 4 | 559 |
| (13,2) | (11,15) | 100 | 20 | 1 | 316 |
| (14,2) | (12,16) | 64 | 5 | 0 | 109 |
| (4,3) | (1,7) | 4 | 0 | 0 | 4 |
| (5,3) | (2,8) | 10 | 0 | 0 | 10 |
| (6,3) | (3,9) | 20 | 0 | 0 | 20 |
| (7,3) | (4,10) | 35 | 0 | 0 | 35 |
| (8,3) | (5,11) | 56 | 0 | 0 | 56 |
| (9,3) | (6,12) | 83 | 2 | 0 | 101 |
| (10,3) | (7,13) | 112 | 12 | 0 | 220 |
| (11,3) | (8,14) | 137 | 31 | 0 | 416 |
| (12,3) | (9,15) | 152 | 48 | 3 | 692 |
| (13,3) | (10,16) | 140 | 44 | 4 | 680 |
| (11,4) | (7,15) | 112 | 12 | 0 | 220 |
| (12,4) | (8,16) | 140 | 34 | 0 | 446 |

The overlap at (2,1) agrees with the [degree-one calculation](differential-certification.md).
For instance, at (12,2) the trivial multiplicity is 1,982 − 652 − 1,203 = 127.
The corresponding vector and adjoint multiplicities are 32 and 4.
Thus the dimension is 127 + 32 × 9 + 4 × 36 = 559.

## Reconstruction and exactness

Run `python tools/b4_bgg.py` for these matrices or `python tools/verify_b4.py` for all B₄ checks.
To reproduce one third-column calculation, for example (7,3), run
`python tools/b4_bgg.py --verify-third 7`. GitHub runs (6,3), (7,3) and (8,3)
separately. All three checks and the main validation must pass before deployment.

The [source](https://github.com/you-qi2121/small-quantum-group-center/blob/main/tools/b4_bgg.py)
reconstructs every matrix and compares the two ranks and matrix digests for each candidate with
[the saved data](higher-bgg.json). The [combined computation](certified-computation.json)
uses the original character enumeration to check candidate completeness and all three chain dimensions.

We use the [integral coefficient module](differential-certification.md) and the BGG multiplicity
complex of [Hemelsoet and Voorhaar, §2](https://arxiv.org/abs/2104.05113).
Index Weyl elements by their images of twice rho. Deleting letters in a reduced word and retaining
length drops of one gives all Bruhat covers. Choose edge signs so that the two paths in every
length-two interval have opposite signs. The verifier checks these relations throughout the graph.

For a cover u < v, normalize the Verma inclusion to have leading coefficient one in the PBW
filtration. For v = sᵢu the operator is fᵢ raised to the power given by the i-th simple-root
coordinate of u·λ − v·λ. Otherwise choose a left descent i of v that minimizes the largest intermediate root height along the division path.
Write t = sᵢv and x = sᵢu. Then x < t is a cover. If Y is the already constructed operator
from x to t, and the powers on x to u and t to v are m and n, the desired X satisfies

```text
X fᵢ^m = fᵢ^n Y.
```

Indeed, the two nonzero composite Verma maps are proportional by uniqueness, and their leading
PBW symbols agree under monic normalization. Ordering the PBW basis with fᵢ last makes the right
division exact term by term after collecting coefficients. The program checks divisibility and
the monic top term. Uniqueness follows from the absence of zero divisors in the enveloping algebra.

Each signed operator acts on the corresponding weight space. The two resulting integer matrices
compose to zero on every source basis vector. For each pivot, the elimination multiplies another
column by a nonzero integer and subtracts an integer multiple of the pivot column, then divides
out common content. These operations preserve rank over the rationals. Subtracting both ranks
from the middle chain dimension gives the exact characteristic-zero multiplicity.

## Second-column invariant ranks

At (4,2), the neighboring chain dimensions are 7,876, 19,687 and 34,239.
The incoming rank is 6,108 and the outgoing rank is 13,569, leaving 10 trivial copies.
There are no nontrivial constituents.

At (5,2) the middle space has dimension 28,037. The two ranks are 9,053 and 18,964,
so this cell and (14,11) each contain exactly 20 trivial copies and no other summands.

For these calculations we eliminate the two matrices together over the rationals.
The incoming columns and outgoing rows are vectors on the middle coordinates.
Their spans are orthogonal because the composition vanishes. Choose a vector
with a nonzero pivot, eliminate its pivot coordinate in its own family, then
remove this vector and delete the pivot coordinate on both sides. The rank of
the pivot family drops by one. The other rank is unchanged because any vector
in the opposite span supported on the deleted coordinate would have to pair
to zero with the pivot vector and hence vanish. The reduced families remain
orthogonal. Counting pivots separately therefore recovers both ranks.

At (9,2), separate and paired rational elimination agree and give 15,486 − 4,933 − 10,445 = 108
trivial copies. The eight vector copies contribute 72 more dimensions.
Lefschetz reflection gives the same dimension 180 at (14,7). The previous
bound of 92 invariant copies increases by 16 in each of the six positions
from (9,2) to (14,7), adding 96 to the full-center lower bound.

## Further ranks in columns two and three

The larger calculations combine paired elimination with the filtration
described below. For each diagonal block the algorithm samples both
short vectors and coordinates of low incidence to reduce fill.

| Atlas (a,b) | Weight | Middle dimension | Incoming rank | Outgoing rank | Multiplicity |
|---|---|---:|---:|---:|---:|
| (6,2) | Trivial | 30,756 | 10,088 | 20,633 | 35 |
| (7,2) | Trivial | 28,550 | 9,111 | 19,383 | 56 |
| (8,2) | Trivial | 22,450 | 7,231 | 15,137 | 82 |
| (8,2) | V | 2,746 | 648 | 2,097 | 1 |
| (10,3) | V | 10,451 | 2,730 | 7,709 | 12 |
| (11,3) | V | 4,260 | 1,097 | 3,132 | 31 |
| (12,3) | Trivial | 10,910 | 3,649 | 7,109 | 152 |
| (12,3) | V | 1,352 | 343 | 961 | 48 |
| (12,3) | A | 236 | 56 | 177 | 3 |
| (13,3) | Trivial | 3,163 | 1,059 | 1,964 | 140 |
| (13,3) | V | 317 | 81 | 192 | 44 |
| (13,3) | A | 48 | 16 | 28 | 4 |

At (12,3), 152 + 48 × 9 + 3 × 36 = 692. The reflected cell (13,4) has
the same decomposition. At (13,3), 140 + 44 × 9 + 4 × 36 = 680.
This is a midpoint.

## Further third- and fourth-column ranks

| Atlas (a,b) | Weight | Middle dimension | Incoming rank | Outgoing rank | Multiplicity |
|---|---|---:|---:|---:|---:|
| (4,3) | Trivial | 175,398 | 43,263 | 132,131 | 4 |
| (4,3) | V | 39,726 | 8,712 | 31,014 | 0 |
| (4,3) | A | 9,456 | 1,868 | 7,588 | 0 |
| (5,3) | Trivial | 293,577 | 89,963 | 203,604 | 10 |
| (5,3) | V | 56,629 | 14,609 | 42,020 | 0 |
| (5,3) | A | 11,953 | 2,484 | 9,469 | 0 |
| (6,3) | Trivial | 338,671 | 108,865 | 229,786 | 20 |
| (6,3) | V | 58,622 | 15,411 | 43,211 | 0 |
| (6,3) | A | 11,563 | 2,366 | 9,197 | 0 |
| (7,3) | Trivial | 298,214 | 97,937 | 200,242 | 35 |
| (7,3) | V | 48,578 | 12,508 | 36,070 | 0 |
| (7,3) | A | 9,642 | 1,787 | 7,855 | 0 |
| (8,3) | Trivial | 218,871 | 70,145 | 148,670 | 56 |
| (8,3) | V | 34,849 | 8,572 | 26,277 | 0 |
| (8,3) | A | 7,301 | 1,293 | 6,008 | 0 |
| (9,3) | Trivial | 133,944 | 43,333 | 90,528 | 83 |
| (9,3) | V | 20,843 | 5,235 | 15,606 | 2 |
| (9,3) | A | 4,273 | 836 | 3,437 | 0 |
| (10,3) | Trivial | 70,405 | 22,651 | 47,642 | 112 |
| (10,3) | V | 10,451 | 2,730 | 7,709 | 12 |
| (10,3) | A | 2,059 | 413 | 1,646 | 0 |
| (11,3) | Trivial | 31,022 | 10,305 | 20,580 | 137 |
| (11,3) | V | 4,260 | 1,097 | 3,132 | 31 |
| (11,3) | A | 812 | 165 | 647 | 0 |
| (11,4) | Trivial | 145,483 | 46,839 | 98,532 | 112 |
| (11,4) | V | 23,491 | 6,316 | 17,163 | 12 |
| (11,4) | A | 5,316 | 1,116 | 4,200 | 0 |
| (12,4) | Trivial | 45,791 | 15,265 | 30,386 | 140 |
| (12,4) | V | 6,591 | 1,733 | 4,824 | 34 |
| (12,4) | A | 1,391 | 295 | 1,096 | 0 |

At each of (4,3) through (8,3), all 11 nontrivial candidates vanish.
For example, at (8,3) the outgoing rank for V is 26,277, which exhausts
the quotient by the incoming image. The first nontrivial constituents
in column three occur at (9,3), with two copies of V.

For $3\le a\le 8$, the dimensions in this column equal $\binom{a}{3}$.
Each Lefschetz injection from $(a-1,2)$ to $(a,3)$ in this range
is therefore an isomorphism, by comparison of the two exact dimensions.
At (9,3) the source (8,2) has 82 trivial copies and one vector copy.
The target has 83 trivial copies and two vector copies, so the cokernel
is the sum of a trivial copy and a vector copy.

At (11,3) and its reflection (13,5), the center has 137 trivial copies
and 31 vector copies, giving dimension 416 in each cell.

The midpoint (12,4) has 140 trivial copies and 34 vector copies.
Its dimension is 140 + 34 × 9 = 446. It occurs once in the total.

## Reduction by the first simple-root coordinate

The program [b4_filtered.py](https://github.com/you-qi2121/small-quantum-group-center/blob/main/tools/b4_filtered.py)
uses the maximal parabolic with Levi of type B₃ obtained by omitting node 1.
For each monomial of weight $w\cdot\lambda$ assign the lexicographic grade
$(d,p,s)$. Here $d$ is minus the first simple-root coefficient of the
weight, $p$ counts horizontal exterior factors outside the Levi, and $s$
counts symmetric factors outside the Levi. The number of outside vertical
factors is $d+p+s$. On the trivial summand $d$ is the parabolic coset length.

Every negative-root operator has nonnegative change in $d$. At fixed $d$,
only Levi operators act. They preserve $p$ and cannot decrease $s$. In
particular, the extension term replacing a horizontal Levi factor by a
symmetric and a vertical factor can increase $s$. The verifier checks the
grading on every nonzero matrix entry. The integral matrices are still
constructed in full. Factoring common left and right factors out of sums
of PBW words reduces repeated applications of root operators.

Write the consecutive matrices as $A,B$ with $BA=0$. On the diagonal of
each grade, paired elimination finds disjoint pivot coordinates in the
middle space for the incoming columns and outgoing rows. The corresponding
incoming minor is nonsingular. Indeed the chosen coordinates and columns
on each diagonal block give a triangular elimination with nonzero pivots.
Eliminations on the opposite family only delete coordinates outside this
minor. Combining the minors gives a block triangular minor of $A$. The
sum of the incoming diagonal ranks must agree with the independent rank
obtained from vanishing in negative Hochschild degrees.

Every cycle modulo the image of $A$ therefore has a unique representative
whose incoming pivot coordinates vanish. Set those coordinates to zero.
In increasing grade order, solve the selected outgoing pivot equations
on their invertible minors, retaining **all** lower-grade contributions.
The remaining coordinates are free parameters until constrained by the
other outgoing equations. Each independent constraint eliminates one
parameter from every coordinate already lifted. These substitutions keep
the effects of higher differentials, including contributions through
grades with zero cohomology. The verifier checks the pivot equations
and imposes every remaining row over the rationals.

If $n$ is the middle dimension and $u,v$ are the sums of the incoming
and outgoing diagonal ranks, the reduced source has dimension $n-u-v$.
If $r$ independent constraints remain, the outgoing rank is $v+r$ and
the answer is $n-u-v-r$. The reduced rank $r$ includes all corrections.

At (11,3), the earlier unfiltered calculation gives an independent test.
The new calculation gives $u=10305$, $v=20457$ and $r=123$. The reduced
source has dimension 260, leaving 137 invariant copies. The original
matrix digests and both full ranks agree.

| Position | Weight | Reduced source | Effective rank | Multiplicity |
|---|---|---:|---:|---:|
| (8,3) | V | 57 | 57 | 0 |
| (9,3) | Trivial | 226 | 143 | 83 |
| (10,3) | Trivial | 261 | 149 | 112 |
| (11,3) | Trivial | 260 | 123 | 137 |
| (11,4) | Trivial | 316 | 204 | 112 |
| (11,4) | V | 143 | 131 | 12 |
| (12,3) | Trivial | 211 | 59 | 152 |
| (12,4) | Trivial | 285 | 145 | 140 |

## A second filtration inside the B₃ Levi subgroup

For the invariant calculation at $(a,3)$ with $4\le a\le8$, the
program refines the preceding grade to $(d,p,s,d',p',s')$.
The extra coordinate $d'$ is minus the second simple-root coefficient
of the full weight. For $p'$ and $s'$, count factors on positive roots
whose first simple-root coefficient is zero and whose second is one.
These are the outer roots for the B₂ Levi subgroup of B₃. When $d$ and
$d'$ stay fixed, every acting root belongs to B₂. The same reasoning
as above proves triangularity, and the program tests it entry by entry.

### Accounting for the extra incoming boundaries

Let $u_0$ and $v_0$ be the sums of the two diagonal ranks for the
refined filtration. The first sum can be strictly smaller than the
full incoming rank $u$. The latter is determined independently by
[exactness in negative Hochschild degrees](README.md#incoming-ranks-for-the-entire-interior).

For each coarse grade, let $A_0,B_0$ be the two maps on that grade.
Let $Q$ consist of the middle coordinates selected as outgoing pivots
on the fine diagonal blocks. The corresponding columns of $B_0$ are
independent by triangularity. Projection away from $Q$ is therefore
injective on the image of $A_0$. Indeed a vector in that image
supported on $Q$ lies in the kernel of $B_0$ and must vanish.

The algorithm solves $A_0^{\mathsf T}y=0$ with $y_Q=0$, in decreasing
order of fine grade. It first uses the selected incoming pivots, then
pivots on independent residual equations. For this step only, work modulo
the prime $2^{31}-1$. A minor nonzero modulo the prime is nonzero over
the rationals. The selected rows of $A_0$ are independent on
each coarse block, and their union gives a nonsingular
minor of $A$ by block triangularity. The program checks that their
total number equals $u$. This check would detect a rank contribution
missed by working within coarse blocks or lost on reduction modulo
the prime. We only use modular independence for a lower bound on
rank. The subsequent outgoing elimination uses rational arithmetic.

Set all these incoming pivot coordinates to zero. As in the preceding
calculation, the forward sweep solves the outgoing pivot equations
and imposes all residual equations, including those between coarse
grades. This leaves $m=f-r$ invariant copies, where $f=n-u-v_0$ and
$r$ is the number of independent residual constraints.

| Position | Middle dimension | Extra incoming pivots | Parameters $f$ | Constraints $r$ | Multiplicity |
|---|---:|---:|---:|---:|---:|
| (4,3) | 175,398 | 46 | 679 | 675 | 4 |
| (5,3) | 293,577 | 177 | 1,974 | 1,964 | 10 |
| (6,3) | 338,671 | 493 | 4,048 | 4,028 | 20 |
| (7,3) | 298,214 | 954 | 5,930 | 5,895 | 35 |
| (8,3) | 218,871 | 1,326 | 6,318 | 6,262 | 56 |

At (6,3) we also computed the outgoing rank using only the fine diagonal
incoming pivots. This leaves 4,541 parameters with 4,028 independent
constraints. Of the resulting 513 dimensions, 108,865 − 108,372 = 493
are still incoming boundaries, leaving 20 invariant copies. The reverse
pass removes these 493 directions before solving the outgoing equations.
The two computations give the same rank, 229,786.

### Matrix storage and exactness

The verifier produces the sparse columns in the original basis and hashes
each matrix in the same order as the unfiltered calculation. It writes
incoming columns to a temporary file for the integral composition check.
It retains the incoming coarse diagonal blocks for pivot selection and groups
every outgoing entry by target grade. The packed fields hold indices
and integer coefficients. Packing rejects values outside their ranges.
All products, sums, pivot operations and divisibility checks use
arbitrary-precision integers. Only one grade at a time needs expanded
row dictionaries. The method still evaluates the ambient matrices.

During the modular reverse pass, one integer stores a vector of residues
in separate groups of 96 bits. A sum of fewer than $2^{32}$ products
of two 31-bit residues is less than $2^{94}$, so there is no carry
between groups. In each group add the three successive 31-bit pieces
and the remaining three bits using $2^{31}\equiv1$ modulo the prime.
Two further folds and replacement of the modulus by zero produce the
canonical residue in each group.

## Bounds on the full center

Apply Lefschetz injection and reflection to each computed multiplicity, taking the maximum
for each cell and highest weight before summing. This gives at least 6,561 trivial copies,
625 vector copies and 26 adjoint copies, hence at least 13,122 dimensions.
In particular, $625\cdot 9+26\cdot 36=6561=9^4$. The Cartan computation now gives equality for the invariant part.
The nontrivial dimension remains a lower bound.

The increase in the full bound from 13,098 to 13,122 comes from
three Lefschetz strings. At (9,3), the increase from 82 to 83 adds
one at each of five positions. At (10,3), the increase from 108 to
112 adds four at each of four positions. The separate computation at
(11,4) confirms 112 on the same string. At the midpoint (12,4), the
increase from 137 to 140 adds three. Thus $5+16+3=24$. The combined
verifier checks these bounds against the known entries and keeps
unresolved total dimensions null.

The ten entries obtained from (4,3) through (8,3) and their reflections
attain the previously propagated bounds. The subsequent [fourth- and fifth-column calculations](README.md#columns-four-and-five) and the [midpoint calculations](cartan.md#diagonal-and-midpoint-calculations) complete the table.
