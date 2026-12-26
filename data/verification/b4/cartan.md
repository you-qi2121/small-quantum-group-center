# Two multiplicity tables for the B₄ principal block

Under the graded Cartan comparison, the trivial representation occurs
6,561 times and the vector representation occurs 625 times. Both counts
include every cell. The [tables](cartan-multiplicities.json) give the
bigraded multiplicities, including zeroes. The [adjoint bound](adjoint.md) completes the list of nonzero multiplicities.

## Inputs and grading

Let $G=\mathrm{Spin}_9$, $\mathfrak g=\mathfrak{so}_9$, $E=\mathfrak t$
and $P=\mathbb C[E^2]$. Write $p_i=(x_i,y_i)$ for the four coordinate
pairs. At position $(r,c)$ the polynomial bidegree is $(a,b)=(16-r,c)$.
We use the [graded comparison and its geometric hypotheses](../c4/cartan.md)
for the normalized isospectral commuting variety, together with the
[Cartan restriction proposition](https://github.com/tritonereid/isospectral-commuting-variety-and-affine-springer-fibers/blob/v101/fiberv101.tex)
in Astra 6.3, research draft version 101 (label `prop:covariants`).
The quantum interpretation uses the same hypotheses as the
[principal-block calculation](README.md). The argument below is conditional
on the comparison. Direct BGG ranks provide independent tests on the
overlapping cells.

For a representation $M$, a polynomial value $F$ in $M^T$ must satisfy

$$
 e_\alpha^j F\in (\alpha(x),\alpha(y))^j\otimes M
 \qquad (j\ge1)
$$

for every root. On the fiber at zero one takes the quotient by the
contractions against $x$ and $y$ of the corresponding covariants with
values in $\mathfrak g\otimes M$. Only the projection to $E\otimes M^T$
enters these contractions. Both representations treated here are self-dual.

For trivial $M$ there are no numerator equations. The projected inputs
are polynomial vectors tangent to all simultaneous walls. In B₄ the
walls are $p_i=0$ and $p_i=\pm p_j$. They are unchanged if the short
coordinate roots are replaced by twice those roots. The invariant form
changes only by a scalar. Thus the [signed-wall algorithm](../../../tools/c4_cartan.py)
applies directly. The B₄ verifier recomputes all 81 bidegrees up to
reflection without taking any dimensions from another Lie type.

## Vector representation

Let $V$ be the 9-dimensional vector representation. Its weights are
$0,\pm e_i$ with multiplicity one. On the zero line a short-root
reflection acts by $-1$, and a long-root reflection acts by $+1$.
Indeed the short-root string through zero is three-dimensional and
the long-root string is trivial. The numerator is consequently

$$
 J=\bigcap_i(x_i,y_i)=\prod_i(x_i,y_i).
$$

The last equality follows monomial by monomial because the variable
pairs are disjoint. A row $R=(R_1,\ldots,R_4)$ of the projected input
must intertwine the reflection on $E$ with its action on the zero line
when restricted to the corresponding wall. Explicitly,

* $R_k$ vanishes on $p_i=0$ for every $i\ne k$.
* $R_i=sR_j$ on $p_i=s p_j$ for $s=\pm1$.

For necessity, the value of a covariant on a wall is fixed by the
corresponding rank-one subgroup, by the first-order conditions for
both opposite roots. Its Cartan projection is therefore fixed by the
reflection. This gives precisely the listed conditions.

For sufficiency there is a direct lift using the [third exterior
power](exterior.md). Under the identification $\mathfrak g=\bigwedge^2 V$
the map $\bigwedge^3 V\to\bigwedge^2 V\otimes V$ sends
$e_i\wedge f_i\wedge v_0$ to
$(e_i\wedge f_i)\otimes v_0$ plus two terms invisible in the Cartan
projection. The wall conditions above describe exactly the restrictions
of these exterior-cube covariants, since this representation has no
weight twice a root. Thus every such row lifts. Writing $\mathcal R$ for the rows above,
the required multiplicity is the bidegree dimension of

$$
 J / \{Rx+Sy : R,S\in\mathcal R\}.
$$

## Exact ranks and degree cutoff

The [vector verifier](../../../tools/b4_cartan.py) separates scalar monomials
by the parity of the four coordinate-pair degrees. The zero line twists
all characters by the same sign character. In component $k$ the input
parities differ from the target exactly at $k$. Keep monomials involving
all pairs in the target and all pairs except possibly $k$ in that input.
Impose $R_i=R_j$ after identifying $p_i=p_j$ by collecting coefficients.
Changing a coordinate sign gives the negative wall in each parity space.

Let $A$ collect the two input wall systems and let $T(R,S)=Rx+Sy$.
With $m$ allowed target monomials, the dimension is

$$
 m-\operatorname{rank}\begin{pmatrix}A\\T\end{pmatrix}
 +\operatorname{rank} A.
$$

This subtracts $\dim T(\ker A)$. The two ranks use exact integer
elimination over the rationals. Coordinate permutations give the factor
$\binom4h$ for a parity pattern with $h$ odd pairs. Exchanging the two
axes gives Lefschetz reflection.

The 16 products choosing one variable from each pair generate $J$ in
degree four. The denominator is a polynomial submodule. The verifier
evaluates every bidegree through total degree eleven up to exchanging
the axes. Every bidegree of degree eleven is zero. Since $P$ is
generated in degree one, every higher degree is zero as well.
In particular, no vector occurs at $r-c\le5$.

## Independent tests

The verifier compares both tables with the old direct calculations
and with the bounds from all 64 interior incoming profiles. In the
two new degree-six cases the vector complexes give

| Position | Middle | Incoming rank | Outgoing rank | Copies |
|---|---:|---:|---:|---:|
| (10,4) | 64,656 | 16,704 | 47,950 | 2 |
| (11,5) | 93,259 | 24,280 | 68,977 | 2 |

At both positions the invariant multiplicity is 83. The other
nontrivial candidates vanish. Thus both dimensions are $83+2\cdot9=101$.
Together with (9,3) and reflections, the five terms in this Lefschetz
string are isomorphic as $G$-modules. Every injection up to the midpoint
is an isomorphism by equality of dimensions.

The [additional BGG records](additional-bgg.json) cover all nontrivial
candidates at (10,4) and (11,5). At (4,4) through (9,4) and at (10,5)
they cover every candidate except the trivial and vector representations.
The [replay](../../../tools/b4_extension.py) enumerates candidates,
checks matrix digests and integral compositions, and uses the
[filtered rational rank calculation](higher-bgg.md). The incoming ranks
must agree with negative-degree vanishing.

The [factorized action](../../../tools/b4_factor_action.py) caches the
action on the symmetric, horizontal and vertical monomials separately.
In the horizontal correction term a new vertical factor must pass all
larger vertical factors to restore the ordered exterior monomial.
A repeated factor gives zero. This is the derivation rule in the
original basis, so all earlier matrix digests remain tests of the
faster computation.

## Diagonal and midpoint calculations

For every diagonal position $(c,c)$ the sheaf cohomology degree is
zero. [Lachowska–Qi II, Theorem 3.6](https://arxiv.org/pdf/1703.02457#page=17)
identifies this line with the span of the corresponding power of the
Poisson bivector. Thus each entry is one-dimensional and trivial.
This independently agrees with the direct calculations through $(4,4)$
and gives the seven positions $(5,5)$ through $(11,11)$.

Fix $i=r-c$. Equivariant Lefschetz gives injections into the next position
$(r+1,c+1)$ until $r+c$ reaches 15 or 16. Reflection preserves the
representation. To exclude further summands at earlier positions it
suffices to exclude them at the last position with $r+c\le16$.
We still compute the trivial multiplicity separately at every position.

| Sheaf degree | Tested position | Other candidate weights tested | Newly determined cells on this line | Dimension per cell |
|---:|---|---:|---|---:|
| 1 | (8,7) | 25 | (6,5), (7,6), (8,7), (9,8), (10,9), (11,10) | 4 |
| 2 | (9,7) | 19 | (7,5), (8,6), (9,7), (10,8), (11,9) | 10 |
| 3 | (9,6) | 22 | (8,5), (9,6), (10,7), (11,8) | 20 |
| 4 | (10,6) | 21 | (9,5), (10,6), (11,7) | 35 |

Each listed position contains only trivial summands.
The weight lists come from the [incoming rank profiles](incoming-ranks.json).
They exhaust every dominant highest weight with nonzero middle term.
For the trivial and vector weights use the tables above. In column seven
we also discard the adjoint and the 44 by the [adjoint calculation](adjoint.md),
and the 84 and 126 by the [exterior-power calculation](exterior.md).
Column six retains direct checks on these four weights as an overlap.

### Rank test for vanishing

Write $A,B$ for the incoming and outgoing differentials and $n$ for the
middle dimension. Exactness in negative Hochschild degrees fixes the
incoming rank $u$ independently. Since $BA=0$, the outgoing rank over
the rationals is at most $n-u$. To prove vanishing it is enough to
exhibit $n-u$ pivots modulo 65,521 on any subset of the outgoing
columns. The corresponding nonzero minor remains nonzero over the
rationals. A failure to reach this bound gives no conclusion.

The [B₄ driver](../../../tools/b4_sparse.py) supplies the orthogonal
root operators, bases, signed Bruhat covers and PBW polynomials to the
[shared sparse helper](../../../tools/c4_sparse.cs). Its checked integer
action packs the exterior subsets into two 16-bit fields and each
symmetric exponent into four bits. The degree bound of eight prevents
carry between exponent fields. Only index and hash operations wrap.
The rank calculation first selects $u$ coordinates and then deletes
the corresponding outgoing columns. It accepts a result only when
all the retained columns are independent modulo the prime. Grade and
sparsity control pivot order. No equation is discarded on the assumption
that different filtration levels are independent.

For middle dimensions of at least 20,000 we start with the [ordered rank
solver](../../../tools/b4_rank.cs), using two levels of the Levi filtration.
For smaller cases the ordinary sparse method runs first. Equal-length
rows can sort differently across runtimes. If a pivot order hits the
fill limit or fails to reach the required rank, the verifier tries other
orders on the same integer matrices. Every success requires the same
nonzero minor size. Exhausting all orders stops verification.
To select coordinates it keeps just the terms of minimum coarse grade in
each incoming column, then chooses pivot indices. This is a heuristic
only. The rank of this auxiliary matrix is never used to deduce the
incoming rank. Each retained outgoing column keeps every term modulo
the prime. Process rows by their largest fine grade, breaking ties
by row length. After a layer, back substitution shortens stored
equations by expressing solved coordinates in the remaining variables.
All operations are over the prime field. At (10,6) the adjoint complex
has dimensions 61,133, 237,687 and 674,695. The independent incoming
rank is 50,496 and the resulting outgoing rank is 187,191.

The earlier fourth- and fifth-column records retain explicit hashes,
integral composition checks and rational outgoing ranks. The midpoint
records instead certify vanishing by the rank bound. If the helper
cannot be compiled the verifier attempts direct rational elimination.
For the fast path use a .NET SDK of version 8 or newer or the Windows
.NET Framework compiler. Compilation takes place in a temporary folder.

Run the following from the repository root with assertions enabled.

```sh
python tools/b4_extension.py 9 6
python tools/b4_extension.py 10 6
python tools/b4_extension.py
python tools/verify_b4.py
```
