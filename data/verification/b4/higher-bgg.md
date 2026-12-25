# Higher BGG calculations for the B₄ principal block

The B₄ principal block has 94 exact cells out of 153, including the first two interior columns. The full center has dimension at least 13,098, with at least 6,537 invariant and 6,561 nontrivial dimensions. The exact entries sum to 10,411.

## Multiplicities

V is the 9-dimensional vector representation and A is the 36-dimensional adjoint representation.
Their highest weights in simple-root coordinates are (1,1,1,1) and (1,2,2,2).
The table lists multiplicities. All other nontrivial multiplicities vanish in the displayed cells.
A question mark leaves the invariant multiplicity and total open. Reflection sends (a,b) to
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
| (9,3) | (6,12) | ? | 2 | 0 | ? |
| (10,3) | (7,13) | ? | 12 | 0 | ? |
| (11,3) | (8,14) | 137 | 31 | 0 | 416 |
| (12,3) | (9,15) | 152 | 48 | 3 | 692 |
| (13,3) | (10,16) | 140 | 44 | 4 | 680 |
| (12,4) | (8,16) | ? | 34 | 0 | ? |

The overlap at (2,1) agrees with the [degree-one calculation](differential-certification.md).
For instance, at (12,2) the trivial multiplicity is 1,982 − 652 − 1,203 = 127.
The corresponding vector and adjoint multiplicities are 32 and 4.
Thus the dimension is 127 + 32 × 9 + 4 × 36 = 559.

## Reconstruction and exactness

Run `python tools/b4_bgg.py` for these matrices or `python tools/verify_b4.py` for all B₄ checks.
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

## Completing column two and continuing column three

For the invariant calculations at (6,2) through (9,2) and (12,3), as well as
the vector calculation at (10,3), the paired algorithm samples both short
vectors and coordinates of low incidence. This changes the order of rational
elimination. Every pivot still uses the orthogonality argument above.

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
| (9,3) | V | 20,843 | 5,235 | 15,606 | 2 |
| (9,3) | A | 4,273 | 836 | 3,437 | 0 |
| (11,3) | Trivial | 31,022 | 10,305 | 20,580 | 137 |
| (12,4) | V | 6,591 | 1,733 | 4,824 | 34 |
| (12,4) | A | 1,391 | 295 | 1,096 | 0 |

At (11,3) and its reflection (13,5), the center has 137 trivial copies
and 31 vector copies, giving dimension 416 in each cell.

At the midpoint (12,4), the 34 vector copies give 306 dimensions.
The adjoint and all other nontrivial candidates apart from V have
multiplicity zero. A question mark in the first table leaves only the
invariant part undetermined. The saved ranks include all vanishing candidates.

## Bounds on the full center

Apply Lefschetz injection and reflection to each computed multiplicity, taking the maximum
for each cell and highest weight before summing. This gives at least 6,537 trivial copies,
625 vector copies and 26 adjoint copies, hence at least 13,098 dimensions.
The combined verifier checks these bounds against the known entries and keeps unresolved
total dimensions null.
