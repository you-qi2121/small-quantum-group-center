# B4 principal block: computations and certificates

All 153 entries of the B₄ principal block are determined under the graded Cartan comparison. Its dimension is 13,122, with 6,561 trivial summands, 625 copies of the 9-dimensional vector representation and 26 copies of the 36-dimensional adjoint. See the [two Cartan multiplicity tables](cartan.md).
The [diagonal theorem and midpoint checks](cartan.md#diagonal-and-midpoint-calculations)
determine the final 25 totals. For sheaf degrees 0 through 4 they are
respectively 1, 4, 10, 20 and 35, all trivial as group representations.
The [adjoint calculation](adjoint.md) bounds the number of copies by 26
and excludes the traceless symmetric square. The [exterior powers](exterior.md)
of dimensions 84 and 126 vanish. The last two midpoint checks therefore
need only 19 and 25 further weights respectively.

## Columns four and five

The [additional BGG ranks](additional-bgg.json) and [Cartan calculation](cartan.md)
determine the following nine positions and eight distinct reflections.
Here V is the 9-dimensional vector representation. Every other nontrivial
candidate vanishes at these positions.

| Position | Reflection | Trivial | V | Dimension |
|---|---|---:|---:|---:|
| (4,4) | (12,12) | 1 | 0 | 1 |
| (5,4) | (12,11) | 4 | 0 | 4 |
| (6,4) | (12,10) | 10 | 0 | 10 |
| (7,4) | (12,9) | 20 | 0 | 20 |
| (8,4) | (12,8) | 35 | 0 | 35 |
| (9,4) | (12,7) | 56 | 0 | 56 |
| (10,4) | (12,6) | 83 | 2 | 101 |
| (10,5) | (11,6) | 56 | 0 | 56 |
| (11,5) | midpoint | 83 | 2 | 101 |

The total is 6,561 + 625 × 9 + 26 × 36 = 13,122. The [Type B page](https://you-qi2121.github.io/small-quantum-group-center/type-b.html#b4-principal)
gives the full table and all three multiplicity tables.

Run `python tools/b4_extension.py` to recompute both tables and the new ranks.
For a directly tested position, a coordinate pair after the script name replays its BGG
matrices. The full B₄ verifier also checks every earlier calculation.
Publication requires both the new and earlier replays to pass.

## Earlier computations

The [higher BGG computation](higher-bgg.md) adds 68 full entries to the
[low-degree computation](differential-certification.md), including reflections.
See the [combined results](certified-computation.json) and [rational ranks](higher-bgg.json).
The catalog lists representations in the exact cells. The propagated multiplicities account for all 153 entries.

## Initial batch (preserved evidence)

The first batch determines **33 of 153 full cell dimensions**, with subtotal
767, and proves that the G-action is **nontrivial**. The remaining 120 full
dimensions were initially unknown. In addition, BGG chain dimensions in 28 interior cells
give multiplicity bounds, including one exact nontrivial multiplicity.

Run from the atlas root, using Python 3.10 or later and no external packages:

```sh
python tools/verify_b4.py
```

The [combined verifier](https://github.com/you-qi2121/small-quantum-group-center/blob/main/tools/verify_b4.py) recomputes the
[initial receipt](initial-computation.json), replays both differential calculations, and checks the current catalog entry.
It runs during atlas validation together with the subsequent differential replay. The initial batch below does not itself claim differential ranks or full interior cell dimensions.

## Conventions and mathematical inputs

Use alpha_i = e_i - e_(i+1) for i < 4 and alpha_4 = e_4, which is short.
Highest weights below are in simple-root coordinates. The Cartan convention
is A[i][j] = <alpha_j, alpha_i^vee>. The root system has 16 positive roots,
Coxeter number 8, and Weyl group order 384.

Let X = G/B and Y = T*X. Atlas coordinates are
(a,b) = ((i+j)/2,(j-i)/2), with dilation weight k = -i-j = -2a.
The center summand is H^i(Y, wedge^j T_Y)_k. For its interpretation as the
small-quantum-group principal-block center, assume odd root order ell > 8
and the standard Springer/Hochschild comparison. The index of connection
is 2, so coprimality follows from oddness.

The geometric comparison is due to
[Bezrukavnikov–Lachowska](https://arxiv.org/abs/math/0609819).
We use the coefficient-module character, BGG multiplicity complex, and
G-equivariant symplectic sl2-action described in
[Hemelsoet–Voorhaar, Theorem 2.6 and Corollary 2.18](https://arxiv.org/abs/2104.05113).
The computations below use these established inputs; they do not assume
triviality of the G-action or an affine Springer dimension conjecture.

## Exact Hodge edges

For b = 0 the coefficient bundle is Omega_X^a. Its cohomology in degree a
is trivial as a G-module, with dimension the number of Weyl elements of
length a. Symplectic Lefschetz reflects (a,b) to (16-b,16-a), giving the
bottom edge as well.

The length distribution, in degrees 0 through 16, is

```text
1, 4, 9, 16, 24, 32, 39, 44, 46, 44, 39, 32, 24, 16, 9, 4, 1.
```

We enumerate all signed permutations and count their inversions on positive
roots. An independent breadth-first enumeration by simple-reflection matrices
agrees element by element, including lengths. The distribution also agrees
with the product of (1+t+...+t^e) for e = 1,3,5,7.
The two edges meet once, so there are 33 cells and subtotal 2*384-1 = 767.

## Interior BGG bounds

As an h-module, the coefficient module has character

```text
V_(j,k) = direct sum over h of
  Sym^(b-h)(u) tensor wedge^h(u) tensor wedge^(j-h)(n),
where j=a+b, k=-2a, and 0 <= h <= b.
```

Here u has the positive-root weights and n their negatives. This is a
character identity; the Borel action is not the naive action on this direct
sum. A character suffices for the chain dimensions used here. For a dominant
weight lambda the degree-d BGG term is the sum of V[w dot lambda] over
Weyl elements of length d. Consequently, if the three neighboring term
dimensions are (p,q,r), its multiplicity in degree i is between
max(0,q-p-r) and q. These bounds require no differential computation.

The receipt covers columns b=1 and b=2 in the half a+b <= 16.
Borel–Weil–Bott screening supplies all candidate highest weights for each
sampled cell. Twice rho is kept integral as (7,5,3,1) in orthonormal
coordinates. The verifier also checks character dimensions against the
symmetric/exterior-power formulas and independently enumerates the exterior
monomials for the five positive column-one witnesses.

The following are the useful nontrivial bounds in this batch. V is the
9-dimensional module of highest weight (1,1,1,1), and A is the 36-dimensional
adjoint module of highest weight (1,2,2,2). Their dimensions are checked
using the Weyl dimension formula.

| Atlas (a,b) | Sheaf (i,j) | Module | Neighboring chain dimensions | Multiplicity |
|---|---|---|---|---|
| (11,1) | (10,12) | V | (5,25,18) | at least 2 |
| (12,1) | (11,13) | V | (2,11,4) | at least 5 |
| (13,1) | (12,14) | V | (0,3,0) | exactly 3 |
| (12,2) | (10,14) | A | (7,21,12) | at least 2 |
| (13,2) | (11,15) | V | (12,50,26) | at least 12 |
| (13,2) | (11,15) | A | (3,4,0) | at least 1 |
| (14,2) | (12,16) | V | (2,7,0) | at least 5 |

In particular, the (0,3,0) complex proves exact multiplicity three in
(i,j)=(12,14), and by reflection also in (12,18). It does not determine
the multiplicity of the trivial module in either cell.

## Propagation and aggregate bounds

Lefschetz injection towards the midpoint, followed by reflection, propagates
a bound at (a,b) to (r,r-a+b) for a <= r <= 16-b. At each cell and highest
weight we take the maximum of all available bounds, so overlapping witnesses
are not counted twice.

The Hodge edges alone give 3,456 invariant dimensions. For the trivial weight,
the chain dimensions (12,53,24) at (14,1) improve the bound from 16 to 17,
also improving its reflection (15,2). The dimensions (3,18,4) at (15,1)
improve its bound from 9 to 11. This gives at least **3,460 invariants**.

The propagated nontrivial bounds give at least **55 copies of V** and
**8 copies of A**, contributing 55*9 + 8*36 = **783 dimensions**.
Thus the full principal-block center has dimension **at least 4,243**.
This is a lower bound, not a proposed full dimension.

The [higher-degree calculation](higher-bgg.md) strengthens these initial bounds.

## Incoming ranks for the entire interior

[The incoming profiles](incoming-ranks.json) cover every $(a,b)$ with
$1\le b\le a$ and $a+b\le16$. They contain 778 candidate-weight records
across 64 positions. For $i=a-b$, the list of dimensions starts in
degree zero and ends in degree $i+1$. Set $r_{-1}=0$ and compute
$r_q=\dim C^q-r_{q-1}$ for $0\le q<i$. Then $r_{i-1}$ is the rank into
the degree contributing to the center. This uses negative Hochschild
vanishing as in the [D₄ principal computation](../d4-f4/README.md).
Indeed $q+(a+b)-2a=q-i<0$ for $q<i$ in the direct sum of
[Hemelsoet–Voorhaar, Theorem 2.5 and formula (1)](https://arxiv.org/abs/2104.05113).
An incoming rank alone normally leaves the outgoing rank and multiplicity open.

The [character verifier](../../../tools/b4_incoming.py) uses the coefficient of
$u^b t^{a+b}$ in the product over positive roots of
$(1+ut e^\alpha)(1+t e^{-\alpha})/(1-u e^\alpha)$.
It encodes four Euclidean coordinates in base 32 after adding 16.
Each coordinate receives at most eight positive factors and seven
distinct negative factors. Even the total count for a fixed power of
$u$ over every exterior degree fits in 64 bits. Thus shift and addition
of these integer arrays give exact character coefficients. The code checks
total dimensions, compares dominant-chamber and signed-permutation chain
counts, and checks the incoming ranks against direct higher BGG elimination.
