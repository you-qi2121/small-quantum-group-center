# The fourth fundamental representation of Sp₈

Write $L=L(\omega_4)$, the 42-dimensional primitive fourth exterior power, and $E=\mathfrak t$. We use the [bigraded Cartan comparison](cartan.md) with the same grading $(a,b)=(16-r,c)$ and the [Cartan covariant criterion](https://github.com/tritonereid/isospectral-commuting-variety-and-affine-springer-fibers/blob/v101/fiberv101.tex#L793-L850) of Astra 6.3, version 101. Here are the additional arguments for this representation.

## Weights and walls

In a symplectic basis put $u_i=e_i\wedge f_i$. Using the quotient of the fourth exterior power by $(\sum u_i)\wedge\bigwedge^2$, we see the following weights.

* All 16 vectors $(\pm1,\pm1,\pm1,\pm1)$ occur once.
* The 24 short roots occur once. For each such weight there are two choices of an extra paired wedge, with their sum removed.
* The zero weight has dimension two. The six $u_i\wedge u_j$ modulo the four sums incident to a given vertex have equal classes for opposite edges. The three perfect matchings on four vertices label these classes, and their sum vanishes. Thus $Z=L^T$ is the permutation module on the three matchings modulo the diagonal. Coordinate sign changes act trivially since a symplectic lift preserves each paired wedge.

For $P=\mathbb C[E^2]$ let $D(Z)$ consist of polynomial maps into $Z$ fixed by each reflection $s$ on its double wall $(E^s)^2$. Let $D(\operatorname{Hom}(E,Z))$ be defined similarly with the conjugation action, requiring $R s=s R$ on that wall. The multiplicity module on the normalized fiber is

$$
D(Z)/\{R x+S y:\ R,S\in D(\operatorname{Hom}(E,Z))\}.
$$

To prove this, recall that a Cartan map into the zero weight space of $V$ is a covariant precisely when $e_\alpha^j F$ lies in $(\alpha(x),\alpha(y))^j$ for every root and all $j\ge1$. Indeed the rank-one test in the invariant case expands the translated map in distinct weights $j\alpha$ with poles of order $j$ before cancellation. Vanishing after substituting $(t,st)$ to order at least $j$ for every $s$ is exactly the specified ideal membership. As $L$ has no weight $2\alpha$, its zero weights belong to root strings of highest weight zero or two. On their zero lines the reflection acts by $1$ or $-1$. This gives the numerator.

For the denominator we project $(\mathfrak g\otimes L)^T$ to $E\otimes Z$ and identify $E$ with its dual by the invariant form. Values of any covariant on a double wall are fixed by the root subgroup since both opposite root operators annihilate them. Their projections therefore commute with the reflection. Conversely there is a linear $W$-equivariant section of the projection whose image is killed by $e_\alpha^2$ for every root. For a long root even $2\alpha$ is absent from $\mathfrak g\otimes L$, since one coordinate would have absolute value four. For a short root $\alpha$ the weight $2\alpha$ has two coordinates of absolute value two. Each must receive a contribution from the adjoint factor, forcing its weight to be $\alpha$ and then the other weight to be $\alpha$ too. This weight space is a line.

Start with the Cartan inclusion. For each positive short root $\alpha$ subtract a multiple of $e_\alpha\otimes v_{-\alpha}$ with $v_{-\alpha}$ nonzero of weight $-\alpha$. Its image under $e_\alpha^2$ spans that line by the length-three root string. A correction indexed by $\beta$ cannot affect a distinct positive short $\alpha$, since the first factor would have to satisfy $\beta+k\alpha=\alpha$ for $k=0,1,2$. No correction with a long root is needed. On weight zero the kernels of opposite squared root operators agree by decomposition into irreducible root strings. The simultaneous kernel is therefore $W$-stable, and averaging this section gives an equivariant section. In that kernel only strings of highest weight zero and two contribute to the zero weight. Hence the wall condition on matrices gives the full covariant criterion on their lifts, as required. Taking $G$-invariants after tensoring the fiber presentation with $L$ now gives the formula. The representation is self-dual.

## Exact calculation

The [rank calculation](../../../tools/c4_omega4.py) uses the sign characters as in the invariant calculation. Choose representatives $(u,v,0)$ for $Z$. A transposition of $i,j$ fixes the matching $m$ containing $ij$ and exchanges the other matchings $p,q$. On this quotient $z_p-z_q$ is anti-invariant and $2z_m-z_p-z_q$ invariant. Thus the value at the wall is fixed precisely when the first functional vanishes. The sum of columns $i,j$ of a relation matrix must be fixed, their difference anti-fixed, and each remaining column fixed. The negative wall follows by a sign change. For a coordinate wall only column $i$ must vanish.

Within one sign character, if $B$ encodes the numerator walls, $A$ the two sets of matrix walls, and $T$ the contractions, the exact multiplicity is

$$
\dim(\text{target})-\operatorname{rank}(B)
-\operatorname{rank}\begin{pmatrix}A\\T\end{pmatrix}
+\operatorname{rank}(A).
$$

Here the target is the entire polynomial value space of that bidegree and sign character. Each contraction of a wall matrix has fixed value on the corresponding wall. The formula therefore follows by rank-nullity. The character dimensions are summed with weights $\binom4h$.

## Finite cutoff

The numerator $D(Z)$ is generated in total degrees at most eight. To see this, let $I_{ij}$ be the ideal of the union of the two pair walls $p_i=\pm p_j$, where $p_i=(x_i,y_i)$. It is generated by

$$
x_i^2-x_j^2,\quad y_i^2-y_j^2,\quad x_iy_i-x_jy_j,\quad x_iy_j-y_ix_j.
$$

Indeed the change to sum and difference variables makes the two wall ideals supported on disjoint variables, so their intersection equals their product. For each matching $m=ij|kl$ put $J_m=I_{ij}I_{kl}$, again an intersection by disjointness. The three cyclic differences of the three coordinates of a value, each difference indexed by the omitted matching $m$, identify $D(Z)$ with the triples in $\bigoplus_m J_m$ summing to zero. Consequently $D(Z)$ is an image of the syzygy module on the 48 quartic generators of $\sum_m J_m$, by summing the three groups of terms separately.

The [degree check](../../../tools/c4_omega4_bound.py) runs homogeneous Buchberger reduction over the rationals in degree reverse lexicographic order. It reduces every non-coprime pair and uses the product criterion for coprime leading terms. Stopping a reduction at the first irreducible leading term suffices since the whole nonzero remainder is adjoined. The minimal generators of the initial ideal number 41, 10 and 8 in degrees 4, 5 and 6 respectively. For a pair of minimal monomials with least common multiple $M$, form the graph on all minimal generators dividing $M$, joining two if their least common multiple strictly divides $M$. When the pair is connected its monomial syzygy is a telescoping sum of multiples of lower-degree pair syzygies. The largest degree of a disconnected pair is eight.

For clarity the same bound holds before passage to the initial ideal. Use a homogeneous Gröbner basis indexed by the minimal leading monomials. Lift each disconnected pair by reducing its S-polynomial to zero. Every homogeneous relation on this basis is generated by the lifts, since the terms of largest common image monomial cancel and can be expressed by monomial pair syzygies, then lowered by subtracting multiples of the lifts. This induction terminates at fixed total degree. Finally express each basis element in the original quartics and each quartic in the basis, homogeneously. The two maps of free modules compose on the original free module to the identity modulo degree-four relations on its generators. The resulting syzygy bound for the original quartics is therefore eight.

All bidegrees through total degree eleven are checked up to exchange of the two coordinates. Every bidegree of total degree eleven vanishes. The quotient is a graded $P$-module generated in degrees at most eight, so every higher degree vanishes as well.
