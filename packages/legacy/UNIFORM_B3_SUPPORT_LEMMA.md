# Uniform support theorem for the b=3 column in type A

Date: 2026-12-13. The argument below is a proof from the stated character and
BGG-term formula. The finite computations at the end are independent checks.
No BGG differential or cohomology multiplicity is computed by this theorem.

## Statement

Let m>=2, theta=e_1-e_m, and suppose

\[
E_{a+3}^{-2a}\cong_T\bigoplus_{s=0}^3
S^s\mathfrak u\otimes\Lambda^{3-s}\mathfrak u
                       \otimes\Lambda^{a+s}\mathfrak n.
\]

In the degree a-3 BGG term, the only possible dominant highest weights are

\[
\begin{gathered}
0,\quad\theta,\quad(2,0,\ldots,0,-2),\\
(2,0,\ldots,0,-1,-1),\quad(1,1,0,\ldots,0,-2),\\
(1,1,0,\ldots,0,-1,-1),\quad
(1,1,1,0,\ldots,0,-1,-1,-1).
\end{gathered}
\]

Omit coordinate patterns requiring more than m entries. Thus the last weight
exists only for m>=6. For m>=6 the nonzero list in fundamental weights is

\[
\theta,\quad 2\theta,\quad
2\omega_1+\omega_{m-2},\quad
\omega_2+2\omega_{m-1},\quad
\omega_2+\omega_{m-2},\quad
\omega_3+\omega_{m-3}.
\]

The statement is uniform in a and m, and does not require the Lefschetz half.
It bounds possible terms; it does not assert that every listed term occurs in
every rank or bidegree, nor that a surviving term contributes cohomology.

**Additional restriction for the last weight.** Its center-degree term can
receive character contributions only from s=0 and s=1. The s=2 and s=3
summands have no weights of its dot orbit in degree a-3.

## 1. Subset identity and the mass bound

Use the exact identity proved in `UNIFORM_B1_B2_SUPPORT_LEMMA.md`. A weight in
the s summand is nu=gamma-sum_(alpha in A)alpha, with |A|=a+s and gamma a sum
of three positive roots. At least 3-s of those roots are distinct, since that
many factors come from an exterior power.

Suppose nu=w dot lambda and length(w)=a-3. With

\[
I=\{\alpha>0:w^{-1}\alpha<0\},\qquad
B=w^{-1}(A\setminus I)\sqcup(-w^{-1}(I\setminus A)),
\]

we have

\[
\lambda=\gamma'-\sum_{\beta\in B}\beta,
\qquad \gamma'=w^{-1}\gamma,
\qquad |B|=3+s+2|I\setminus A|\ge3+s.
\tag{1}
\]

Here B is a subset of positive roots. The three roots in gamma' may at first
have either sign, but retain the exterior distinctness requirement.

Taking initial coordinate sums L_r yields

\[
\sum_{\lambda_i>0}\lambda_i=\max_r L_r(\lambda)\le3.
\tag{2}
\]

Positive mass zero, one and two give precisely the first six coordinate
patterns in the statement. It remains to classify positive mass three.

## 2. A cut of mass three separates two small blocks

Write the positive coordinates of lambda as a partition P of 3, and the
absolute values of its negative coordinates in reverse order as a partition
Q of 3. Each of P,Q is one of

\[
(3),\qquad (2,1),\qquad (1,1,1).
\]

Let p and q be their respective lengths. Then lambda has positive entries in
positions 1,...,p, negative entries in positions m-q+1,...,m, and zero entries
between them. Its cut sums are 3 at every cut p,...,m-q.

For each such cut, all three roots of gamma' must have cut value +1: each has
cut value at most one, and their sum must be at least three. Therefore every
root of gamma' is positive, starts in the first p positions and ends in the
last q positions. In particular it has the form

\[
e_i-e_j,\qquad 1\le i\le p,\quad m-q+1\le j\le m.
\]

All middle cut sums of delta=gamma'-lambda are zero. Every root of B has
nonnegative cut sums, so none can cross a middle cut. Thus

\[
B=B_L\sqcup B_R,
\]

where B_L consists of roots entirely inside the first p positions and B_R of
roots entirely inside the last q positions. This also covers the case with no
zero coordinates: the single cut between the two blocks has coefficient zero
in delta and excludes roots crossing it.

Let u_i be the number of the three roots of gamma' that start at i. Then

\[
u=P+\sum_{\beta\in B_L}\beta,
\qquad u_i\ge0,\qquad \sum_i u_i=3.
\tag{3}
\]

Reflecting the last q coordinates and changing signs gives exactly the same
formula for Q and the endpoint counts v. Reflection with sign preserves
positive roots and subset cardinalities, so both blocks obey the same small
enumeration below.

## 3. Exact block calculation

For a partition P of 3, list subsets C of the positive roots on its p positions
for which P+sum_C beta has nonnegative coordinates.

| P | Allowed C | Resulting count vector u | Size |
|---|---|---|---:|
| (3) | empty | (3) | 0 |
| (2,1) | empty | (2,1) | 0 |
| (2,1) | {e_1-e_2} | (3,0) | 1 |
| (1,1,1) | empty | (1,1,1) | 0 |
| (1,1,1) | {e_1-e_2} | (2,0,1) | 1 |
| (1,1,1) | {e_2-e_3} | (1,2,0) | 1 |
| (1,1,1) | {e_1-e_3} | (2,1,0) | 1 |
| (1,1,1) | {e_1-e_2,e_2-e_3} | (2,1,0) | 2 |
| (1,1,1) | {e_1-e_2,e_1-e_3} | (3,0,0) | 2 |

This table is exhaustive. In the length-three case there are only eight
subsets of the three positive roots. The two omitted subsets,
{e_2-e_3,e_1-e_3} and the full set, give respectively (2,2,-1) and (3,1,-1),
which are impossible endpoint counts.

Consequently the block-size bounds for P=(3),(2,1),(1,1,1) are respectively
0,1,2. Also:

* In the (2,1) block, size one forces all three starts or endpoints to coincide.
* In the (1,1,1) block, size two forces the count vector to be (2,1,0) or
  (3,0,0), so at most two starts or endpoints are used.

## 4. Exclude every non-fully-split mass-three pattern

If the pair (P,Q) is neither ((1,1,1),(1,1,1)) nor one of the two mixed pairs
((2,1),(1,1,1)) and its reverse, the block bounds give |B|<=2. This contradicts
|B|>=3+s for every s.

For either mixed pair, |B|<=3. If s>=1 this is again strictly below the required
3+s. The only remaining possibility is s=0 and |B|=3. Then the (2,1) block
must have size one and the (1,1,1) block size two. The table forces all three
roots of gamma' to share one endpoint, while the other endpoint takes at most
two values. There are therefore at most two distinct roots in gamma'. But
s=0 means gamma came from exterior^3(u), whose three roots are distinct; Weyl
action preserves distinctness. Contradiction.

Thus the only possible positive-mass-three pattern is

\[
P=Q=(1,1,1),\qquad
\lambda=(1,1,1,0,\ldots,0,-1,-1,-1).
\]

This proves the stated list in every rank.

## 5. Sharper information for the fully split weight

Both blocks now have size at most two, so |B|<=4. Combining this with the
**exact** equality in (1), rather than only its inequality, gives:

| s | Necessary value of |B| | Consequence |
|---|---:|---|
| 0 | 3 | Block sizes are (1,2) or (2,1), and I is a subset of A |
| 1 | 4 | Both block sizes are 2, and I is a subset of A |
| 2 | Impossible | Required size is at least 5 |
| 3 | Impossible | Required size is at least 6 |

For s=1 the exterior square contributes two distinct roots. The size-two
count vectors on either side are (2,1,0) or (3,0,0). The pair with both count
vectors (3,0,0) would make all three roots identical, namely theta, and is
therefore excluded even though it satisfies the cardinality bound. At least
one side must have count vector (2,1,0). The other cases are not excluded by
these necessary conditions.

These restrictions concern the center-degree weight spaces. They do not assert
that the entire BGG complex or all its neighboring weight spaces lie in the
same two character summands.

## Independent checks and SL6 scope

`uniform_b3_block_check.py` exhaustively enumerates the block subsets and all
multisets of three roots joining the two endpoint blocks. It checks all nine
pairs of partitions of 3, enforces the exterior distinctness condition and
the exact cardinality constraint (including parity) for each s, and verifies
that these conditions can hold only in the fully split case with s=0 or s=1.

`sl6_b3_full_support.py` independently computes the complete SL6 characters
and dominant inverses for every a=3,...,15, including the diagonal and both
Lefschetz halves. It saves exact center-term and full-chain dimensions for
every surviving candidate in `sl6_b3_full_support.json` and a readable copy
in `sl6_b3_full_support.txt`.

Neither check is used as a substitute for the proof above. The theorem does
not prove G-triviality of the b=3 column; the six possible nonzero types still
require differential calculations where they survive support.
