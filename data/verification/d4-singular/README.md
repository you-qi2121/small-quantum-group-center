# Singular blocks in type D₄

We index the tables by the 15 nonempty subsets $J$ of the four simple
roots. Node 2 is central. Triality permutes nodes 1, 3 and 4. A row in the
summary gives all the subsets obtained from one representative by triality.
The number of subsets does not count inequivalent blocks or central characters
at any particular root order.

## Results

| Stabilizer subsets | N | Center | Invariant | Adjoint copies | Interior calculations |
|---|---:|---:|---:|---:|---:|
| {1}, {3}, {4} | 11 | 1,309 | 1,029 | 10 | [30](j1.json) |
| {2} | 11 | 1,309 | 1,029 | 10 | [30](j2.json) |
| {1, 2}, {2, 3}, {2, 4} | 9 | 357 | 245 | 4 | [20](j12.json) |
| {1, 3}, {1, 4}, {3, 4} | 10 | 553 | 441 | 4 | [25](j13.json) |
| {1, 2, 3}, {1, 2, 4}, {2, 3, 4} | 6 | 63 | 35 | 1 | [9](j123.json) |
| {1, 3, 4} | 9 | 217 | 189 | 1 | [20](j134.json) |
| {1, 2, 3, 4} | 0 | 1 | 1 | 0 | [0](j1234.json) |

Here $N=\dim G/P_J$. The adjoint representation has dimension 28 and
highest weight $(1,2,1,1)$ in simple-root coordinates. The computation
tests every candidate highest weight, including those with zero multiplicity.

For example, take $J=\{1,2,3\}$ and $(a,b)=(4,2)$.
For the trivial weight the three chain dimensions are $(0,10,20)$
and the two ranks are $(0,8)$. For the adjoint weight the dimensions
are $(0,1,0)$, so it survives with multiplicity one. The other candidates
give zero. This single entry has dimension $2+28=30$.
The other entries together contribute 33 trivial copies.
For $J=\{1,2,3,4\}$ the variety is a point, giving the Steinberg block.

## Geometric inputs and conventions

Use the parabolic Springer comparison in
[Lachowska–Qi II, Theorem 2.1 and Corollaries 2.2 and 2.4](https://arxiv.org/abs/1703.02457)
under its hypotheses, in particular prime order $\ell>6$.
The table describes the center of one block with parabolic stabilizer
$W_J$. Set $X=G/P_J$, $Y=T^*X$ and take $P_J$ containing the negative
Borel. The entry at $(a,b)$ is the dimension of
$H^{a-b}(Y,\wedge^{a+b}T_Y)^{-2a}$. The Weyl group has 192 elements.
We enumerate it by simple reflections and independently as even signed
permutations, comparing lengths element by element. Minimal representatives
of $W/W_J$ give the Hodge edge $b=0$ as a sum of trivial modules. The
length polynomial multiplied by the Levi length polynomial must recover
that of the full Weyl group.

Symplectic Lefschetz identifies $(a,b)$ with $(N-b,N-a)$ equivariantly.
We compute all interior entries with $a+b\le N$ directly, including the
midpoints. We also check that multiplicities increase weakly towards
each midpoint. Diagram automorphisms transport both the stabilizer and
the simple-root coordinates of every weight. All choices inducing the
same subset must give identical records.

## Coefficients and ranks

Write $\mathfrak n$ for the negative nilradical of $\mathfrak p_J$.
After eliminating the parabolic directions in the tangent presentation,
a vector-space basis is given by monomials in

$$
\bigoplus_{h=0}^b S^{b-h}(\mathfrak n^*)\otimes
\wedge^h(\mathfrak g/\mathfrak p_J)\otimes\wedge^{a+b-h}\mathfrak n .
$$

The action includes the extension terms. Represent $\mathfrak{so}_8$
by matrices preserving the split pairing. The first two sets of root
spaces are the positive complement and its transpose. All Levi spaces
belong to the parabolic. Act on the symmetric coordinates by the dual
action and on the vertical factors by brackets. On a horizontal factor,
a bracket in $\mathfrak p_J$ is replaced by the negative of its linear
vector field on $\mathfrak n$, with the exterior reordering sign.
The verifier checks the Lie brackets, stability of the nilradical and
commutator relations on sample monomials.

Pulling the coefficient bundle back along $G/B\to G/P_J$ preserves
cohomology since the fiber is a Levi flag variety with no higher
structure-sheaf cohomology. This permits the full BGG complex, using
the parabolic coefficients above. For each weight in the character,
move its rho shift to the dominant chamber, discarding singular shifts.
Retain the dominant candidates in degree $a-b$. The code independently
counts their three chain dimensions using even signed permutations and
checks them against the actual monomial bases.

The shared [BGG construction](../b4/higher-bgg.md#reconstruction-and-exactness)
uses integral PBW operators and checks zero composition over the integers.
For each weight, subtract the incoming and outgoing rational ranks from
the middle dimension. The two ranks are computed by paired elimination
on orthogonal families. The JSON files record the full candidate lists,
chain dimensions, ranks, multiplicities and both matrix digests.
No predicted invariant dimension is used to supply any rank.

## Reproduction

Run `python tools/d4_singular.py` from the repository root with Python
3.10 or later. The [verifier](../../../tools/d4_singular.py) rebuilds the
seven representative calculations, checks the triality transports and
compares all 15 entries with the catalog. It also repeats the principal
control $(10,2)$ of dimension 175 and direct checks for $J=\{3\}$ and
$J=\{1,2,4\}$. The shared code is in
[orthogonal_coefficients.py](../../../tools/orthogonal_coefficients.py)
and [rank_four_bgg.py](../../../tools/rank_four_bgg.py).
