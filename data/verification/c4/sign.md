# C₄, total degrees 16 and 15

These arguments use two different comparisons. For the diagonal they require only the geometric interpretation of the center. In total degree 15 they also use the **parabolic** normalized fiber comparison, including its grading. These arguments handle the diagonal and reduce the rank computation one step away from it. The [midpoint verification](midpoints.md) handles the remaining candidates.

## The diagonal

For the diagonal we use [Lachowska–Qi II, Theorem 3.6](https://arxiv.org/pdf/1703.02457#page=17). We give the argument for triviality here to make clear what is used for partial flags.

On $X=G/P$ of dimension $n$ let $Y=T^*X$ and give fiber coordinates weight one. Let $\pi:Y\to X$ be the bundle projection. In the [grading of the Atlas](cartan.md) the cell $(r,c)$ is $H^{r-c}(Y,\Omega_Y^{r+c})_c$ after lowering indices with the symplectic form. Under ordinary Hochschild–Kostant–Rosenberg, the summand $H^q(Y,\Omega_Y^p)$ has homological degree $p-q$, here $2c$. The identification with degree-zero Hochschild cohomology of the block uses the additional dilation grading and the geometric comparison.

The sequence
$$
0\to\pi^*\Omega_X^1\to\Omega_Y^1\to\pi^*T_X\to0
$$
has relative term of weight one. Its exterior filtration and the affineness of $\pi$ show that $(\pi_*\Omega_Y^{2c})_c$ has successive quotients

$$
\operatorname{Sym}^{c-j}T_X\otimes\bigwedge^jT_X\otimes\Omega_X^{2c-j},
\qquad 0\le j\le c.
$$

The last piece $j=c$ is a quotient of the filtered bundle. For $j<c$ the displayed bundle is a direct summand of $T_X^{\otimes c}\otimes\Omega_X^{2c-j}$ and has no global sections by [Lachowska–Qi II, Corollary 3.11](https://arxiv.org/pdf/1703.02457#page=18). Indeed a compact-real-form invariant Kähler metric in the positive anticanonical class is Kähler–Einstein. To see this, the Ricci form and the metric form are invariant and cohomologous in the same normalization, so averaging a global $\partial\bar\partial$ potential makes it constant. The displayed tensor bundle then has scalar mean curvature proportional to $c-(2c-j)=j-c$, negative for $j<c$.

Consequently $H^0(Y,\Omega_Y^{2c})_c$ injects equivariantly into $H^0(X,\operatorname{End}(\bigwedge^c T_X))$. This endomorphism bundle has zero mean curvature, so every holomorphic section is parallel by the integrated Bochner formula. The Hermitian metric identifies the parallel endomorphisms with parallel forms of type $(c,c)$. These forms are harmonic. The connected compact real form $K$ acts trivially on cohomology and preserves harmonic representatives, so it fixes all of them. Zariski density of $K$ gives triviality of the $G$-action. This argument needs no stability assertion for exterior powers. For $\mathrm{Sp}_8/B$, the existing invariant table gives dimension one for each such cell.

## Weyl sign

Write $R$ for the normalized isospectral coordinate ring, $F=R/(X,Y)$ for the quotient at the matrix origin and $W$ for the signed permutation group. We use the [parabolic trace and fiber comparison](https://github.com/tritonereid/isospectral-commuting-variety-and-affine-springer-fibers/blob/v101/fiberv101.tex#L568-L679) and [graded Serre pairing](https://github.com/tritonereid/isospectral-commuting-variety-and-affine-springer-fibers/blob/v101/fiberv101.tex#L1261-L1313) in Astra 6.3, version 101. For $n_P=\dim(G/P)$ they give

$$
\left((F^{W_P})_{a,b}\right)^*
\cong H^{n_P-a-b}(T^*(G/P),\Omega^{n_P-a+b})_b
$$

as $G$-modules. On the left $W$ acts on the two Cartan coordinates, without a sign twist. In particular $F$ itself, before dualization, is the representation under discussion. Serre duality is used here for the multiplicities of $G$ only.

For $a+b=15$, apply this statement to every minimal parabolic $P_s$ over $B$, so $W_{P_s}=\{1,s\}$ and $n_{P_s}=15$. The diagonal result proves that $(F_{a,b})^s$ is $G$-trivial. Thus for any nontrivial simple $G$-representation $L$, every simple reflection acts by $-1$ on $(F_{a,b}\otimes L)^G$. The only Weyl type possible is the sign character $\det E$ on the reflection representation $E$. The sign here follows from the fixed spaces of the simple reflections.

The action of $W$ on the Cartan restriction of a $G$-covariant combines permutation of the spectral labels with the action on its value. For $w\in W$, the action on a restricted function $f$ is $w f(w^{-1}p)$, by returning the conjugated matrix pair to the ordered diagonal with a lift of $w$. Thus sign means $f(wp)=\det(w)\,w f(p)$. Since $-1\in W$ has determinant $+1$ in rank four, total degree 15 forces the value into the negative eigenspace of $-1$ on $L^T$. Let $V$ denote the defining symplectic space. This excludes $L(2\omega_2)$ of dimension 308 and $L(4\omega_1)$ of dimension 330. For the latter, each zero monomial in $\operatorname{Sym}^4 V$ consists of two paired factors $e_i f_i$. For the former use $\operatorname{Sym}^2 L(\omega_2)$, where the zero space comes from paired wedges or from products of opposite one-dimensional weight spaces. Both contributions are fixed by $-1$. The same argument for $\operatorname{Sym}^2 L(\omega_4)$ excludes $L(2\omega_4)$ of dimension 594. Indeed the primitive fourth exterior power has one-dimensional nonzero weight spaces and its zero space is spanned by products of paired wedges. A lift of the longest element squares to $+1$ on these even exterior powers.

## Two scalar wall calculations

Use $p_i=(x_i,y_i)$ and write $I_{ij}^\pm=(x_i\mp x_j,y_i\mp y_j)$. A covariant of sign can be lifted from $F$ to $R$ preserving both its $G$ and $W$ conditions by exactness of invariants and sign projection. Its Cartan restriction takes values fixed by the rank-one subgroup on every doubled wall. This follows from the [Cartan criterion](https://github.com/tritonereid/isospectral-commuting-variety-and-affine-springer-fibers/blob/v101/fiberv101.tex#L793-L850), which requires $e_\alpha^m f\in(\alpha(x),\alpha(y))^m$ for all roots and $m\ge1$. In particular the value is reflection-fixed on its wall, whereas the sign law requires it to be reflection-anti-invariant there. Every component therefore vanishes on every wall.

Fix $\epsilon=1$ or $2$. For bidegree $(a,b)$ consider polynomials alternating in the labels $3,4$, odd under each coordinate flip $2,3,4$, of parity $a+b-3$ under flip 1. Require vanishing on all doubled walls $p_i=0$ and $p_i=\pm p_j$, with order at least $\epsilon$ in the ideals $I_{12}^\pm$. Denote this space by $D^\epsilon_{a,b}$ and use $J^\epsilon_{a,b}$ when omitting the wall $p_1=0$.

Multiplication by $x_1,y_1$ maps $D^\epsilon_{7,7}\oplus D^\epsilon_{8,6}$ into $D^\epsilon_{8,7}$. Its kernel is exactly $(y_1 h,-x_1 h)$ with $h\in J^\epsilon_{7,6}$. Indeed $x_1,y_1$ are coprime. On every other wall, multiplication by $x_1$ is injective modulo its ideal and its prescribed power, as is seen by linear coordinates adapted to the wall. The exact dimensions computed by the [accompanying verifier](../../../tools/c4_sign.py) are

| Order | $D_{8,7}$ | $D_{7,7}$ | $D_{8,6}$ | $J_{7,6}$ |
|---|---:|---:|---:|---:|
| 1 | 306 | 226 | 217 | 137 |
| 2 | 188 | 131 | 125 | 68 |

Thus in both cases $D^\epsilon_{8,7}=x_1 D^\epsilon_{7,7}+y_1 D^\epsilon_{8,6}$. The verifier uses one alternating difference per free monomial orbit under $(34)$. It tests positive pair walls by substitution, and order two by also testing the two first normal derivatives on $p_1=p_2$. The negative pair walls follow by parity. The coordinate walls are imposed on the monomial basis.

## The 315-dimensional representation in degree 15

This gives a check independent of the [all-degree calculation](c4_315.md).

Let $V$ have symplectic basis $e_i,f_i$ and set $u_i=e_i\wedge f_i$. The highest-weight summand of $V\otimes\bigwedge^3V$ has highest weight $\omega_1+\omega_3$ and dimension 315. Its ambient tensor product has weight-zero basis

$$
A_{ij}=e_i\otimes(f_i\wedge u_j)-f_i\otimes(e_i\wedge u_j),\qquad
S_{ij}=e_i\otimes(f_i\wedge u_j)+f_i\otimes(e_i\wedge u_j)
\quad(i\ne j).
$$

A lift of flip $i$ sends $e_i\mapsto f_i,\ f_i\mapsto-e_i$. Consequently the $A$ symbols are even under all flips, and $S_{ij}$ is odd precisely under flip $i$. Only the $S$ terms occur in total degree 15 and Weyl sign. Write the restrictions as $\sum S_{ij} g_{ij}$. Then $g_{12}$ belongs to $D^1_{8,7}$ by the sign law. Decompose it as $x_1 a_{12}+y_1 b_{12}$ and extend both inputs from $(1,2)$ to all ordered pairs by the sign law for the $A$ symbols. This is well-defined since the stabilizer in the permutation group is generated by $(34)$, both input polynomials are alternating there, and they are odd under all flips. Hence $g_{ij}=x_i a_{ij}+y_i b_{ij}$ for all pairs.

The maps with coefficients $a_{ij},b_{ij}$ on the $A$ symbols give covariants by the Cartan criterion. Every component vanishes on every wall, and $V\otimes\bigwedge^3V$ has no weight $2\alpha$ for any root. Acting by $X,Y$ on the first factor of these covariants gives the desired restriction, so the original covariant is in the ideal $(X,Y)$ by equality on the dense semisimple locus. Projection to the simple summand commutes with passage to that ideal.

## The 594-dimensional representation of highest weight $2\omega_1+\omega_2$

This simple summand, with orthogonal coordinates $(3,1,0,0)$, occurs in $V\otimes\operatorname{Sym}^3 V$. For example, a highest-weight vector is $e_1\otimes e_1^2e_2-e_2\otimes e_1^3$. The negative eigenspace of the longest element on the zero weight space has basis

$$
U_{ij}=e_i\otimes f_i e_j f_j-f_i\otimes e_i e_j f_j\qquad (1\le i,j\le4).
$$

Here multiplication after the tensor sign is symmetric. The flip character is odd precisely at $j$. Write the sign restriction as $\sum U_{ij}g_{ij}$. Subtract the image of $\sum_j g_{jj} e_j f_j$ under the equivariant map
$$
q\longmapsto\sum_i (e_i\otimes f_i q-f_i\otimes e_i q)
$$
from $\operatorname{Sym}^2V$. This is a covariant because its input vanishes on every wall and $\operatorname{Sym}^2V$ has no weight $2\alpha$. The image is killed by projection to the 594-dimensional summand, as the source is the adjoint. We may now take $g_{ii}=0$.

For $\alpha=e_i-e_j$ let $e_\alpha$ send $e_j$ to $e_i$ and $f_i$ to $-f_j$. Among the off-diagonal symbols, only $U_{ij},U_{ji}$ have nonzero image under $e_\alpha^2$. Both images equal
$$
-2(e_i\otimes e_i f_j^2-f_j\otimes e_i^2 f_j).
$$
Thus $g_{ij}+g_{ji}$ vanishes to order two on $p_i=p_j$. As $g_{ji}(p)=-g_{ij}((ij)p)$ and $g_{ij}$ already vanishes there, the sum equals $2g_{ij}$ modulo the square of the wall ideal. Coordinate flips give the negative pair wall as well. In particular $g_{21}\in D^2_{8,7}$.

Write $g_{21}=x_1a_{21}+y_1b_{21}$ and extend as before, now on the symbols $u_i\otimes u_j$ in $\bigwedge^2V\otimes\bigwedge^2V$ for $i\ne j$. These are even under all flips. Then $g_{ij}=x_j a_{ij}+y_j b_{ij}$. The two inputs lift to covariants. Indeed in each exterior factor the root operator has square zero on $u_i$, and the squared operator on the product can be nonzero only at the short roots on the pair $i,j$. These are exactly the walls where order two was imposed. All higher tests vanish.

Embed each exterior square into the tensor square by $e\wedge f\mapsto e\otimes f-f\otimes e$ and project to a symmetric power by the usual quotient map. Acting by $X$ on the third factor and symmetrizing the final three factors sends $u_i\otimes u_j$ to $2 x_j U_{ij}$ on the diagonal, with the same formula for $Y$. Dividing by two gives a relation in $(X,Y)$ after projection, as required.

Thus both representations of dimension 594 and the representations of dimensions 308 and 330 are excluded at $(a,b)=(8,7)$, or $(r,c)=(8,7)$ in the Atlas. This is the last position with $r-c=1$ before reflection. Equivariant Lefschetz gives the same exclusions on that entire line. The remaining cases there are covered by the 315-dimensional calculation, the three full tables and the direct BGG tests.

For higher sheaf cohomology the filtration need not give an injection into the endomorphism bundle. The long exact sequences have connecting maps. The diagonal argument therefore does not by itself determine the higher rows.
