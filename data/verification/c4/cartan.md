# The invariant multiplicities in type C₄

For the geometric principal block let $X=G/B$, $N=\dim X=16$, $Y=T^*X$ and $\pi\colon Y\to X$. In the Atlas cell $(r,c)$ put $a=N-r$, $b=c$. The invariant computation uses the bigraded Cartan comparison below. Its geometric inputs are independent of the BGG rank computations and of any dimension conjecture. The quantum interpretation has the same localization hypotheses as the rest of the table.

## Bigraded comparison

We use the principal-block case of the [iterated forms resolution](https://github.com/tritonereid/isospectral-commuting-variety-and-affine-springer-fibers/blob/v101/fiberv101.tex#L446-L571), [Serre pairing](https://github.com/tritonereid/isospectral-commuting-variety-and-affine-springer-fibers/blob/v101/fiberv101.tex#L1261-L1313) and [Cartan restriction](https://github.com/tritonereid/isospectral-commuting-variety-and-affine-springer-fibers/blob/v101/fiberv101.tex#L793-L865) in the research draft by Astra 6.3, version 101. We spell out the argument to specify the grading and the inputs needed here.

Temporarily count a fiberwise linear function with weight one. Symplectic lowering of $r+c$ tangent factors changes weight $-r$ to $c$. The geometric cell is therefore $H^{r-c}(Y,\Omega_Y^{r+c})_c$. On $X$ take the algebra of iterated forms generated in coordinates $z_i$ by odd $d_1z_i,d_2z_i$ and even $d_1d_2z_i$. Use the chain rule for two anticommuting differentials and count occurrences of $d_1,d_2$ for the bidegree. Denote its $(a,b)$ bundle by $D^{a,b}$.

In cotangent coordinates $z_i,p_i$ let the three generators act on forms on $Y$ by $dz_i\wedge$, $\partial_{dp_i}$ and $\partial_{p_i}$. For a function $f$, the mixed operator is the Lie derivative along translation by $df$. Its second derivative term obeys the mixed chain rule, so these formulas are intrinsic. Application gives a perfect pairing of $D^{a,b}$ with $(\pi_*\Omega_Y^{N-a+b})_b$ into $\omega_X$. Indeed each monomial $p^m\,dp_J\wedge dz_I$ pairs only with the complementary monomial $d_1z_{I^c}\,d_2z_J\,(d_1d_2z)^m$, with coefficient $\pm m!$. Serre duality and affineness of $\pi$ identify the dual cell with $H^{a+b}(X,D^{a,b})$.

For a Lie algebra $\mathfrak l$ let $K(\mathfrak l)$ be the Koszul algebra on its pair of variables $U,V$ with odd generators $\varepsilon$ of bidegree $(1,1)$ and $\partial\varepsilon=[V,U]$. Write $K(\mathfrak b_X)$ for the corresponding homogeneous sheaf on $X$. Over $K(\mathfrak g)$ give $D^{a,b}$ degree $-a-b$ and differential on generators

$$
\partial d_1f=V_U f,\qquad\partial d_2f=V_V f,\qquad
\partial d_1d_2 f=d_2(V_Uf)-d_1(V_Vf)+V_\varepsilon f ,
$$

where $V_U$ is the action field $U\bmod\mathfrak b_X$, so $[V_U,V_V]=-V_{[U,V]}$. The formulas respect the chain rule and square to zero. Restriction to $\mathfrak b_X$ and removal of positive form weights gives a resolution of $K(\mathfrak b_X)$. Locally split $\mathfrak g\otimes\mathcal O_X\to T_X$. Replacing the tangent components of $\varepsilon$ by the differentials of the mixed generators splits off contractible pairs. Filtering by the remaining exterior generators leaves on the associated graded the Koszul resolution of the two independent linear conditions $U,V\in\mathfrak b_X$. The increasing filtration by iterated form weight on a finite affine Čech cover gives successive free $K(\mathfrak g)$ complexes tensored with bounded vector space complexes. Thus the resolution computes derived base change to the augmentation, where the form differential vanishes.

Filter $K(\mathfrak b_X)$ by the powers of the odd Cartan cycles. These cycles form the trivial subbundle $\mathfrak t^*\subset\mathfrak b_X^*$ annihilating $[\mathfrak b_X,\mathfrak b_X]$. The quotient by them is the affine pushforward from the total space of $\mathfrak b_X\oplus\mathfrak b_X$ of the bracket complex of [Ginzburg, Corollary 4.5.3](https://arxiv.org/abs/1108.5367). Its global hypercohomology is the coordinate ring $R$ of the normalized isospectral commuting variety concentrated in degree zero. The $j$th graded piece therefore contributes only in degree $-j$. This proves vanishing in positive degrees and identifies degree zero with $R$. Since $K(\mathfrak g)$ and the resolved global sections are connective, degree zero of the derived augmentation is the ordinary quotient $R/(U,V)$ by all matrix entries. Its bidegree $(a,b)$ is $H^{a+b}(X,D^{a,b})$.

## Cartan quotient

Set $P=\mathbb C[x_1,\ldots,x_4,y_1,\ldots,y_4]$ and $E=\mathfrak t$. On the locus with joint Cartan centralizer, a $G$-equivariant map to the adjoint representation is given by a polynomial map $F\colon E^2\to E$. Regularity on this locus gives polynomiality because the omitted set on the Cartan has codimension two. To test extension on the normalization it suffices to test the divisors over $H\times H$ for a single root hyperplane $H=\ker\alpha$ by [Ginzburg, Lemma 6.2.2 and Corollary 2.6.5](https://arxiv.org/abs/1108.5367). At a generic point take $\alpha(x)=t,\ \alpha(y)=st$ and conjugate by $\exp(-e_\alpha/t)$. This gives $(x+e_\alpha,y+se_\alpha)$ and dominates the boundary since the two rank-one nilpotent parts are proportional and the first is generically nonzero. The family with all $G$-translates lifts to the normalization, since the parameter space is normal and the map is dominant. A generic boundary point is smooth since the first matrix is regular. Dominance on each such divisor therefore detects any pole. The only possible pole of the transported $F$ has coefficient $\alpha(F)$ divided by $t$. Since $s$ is free this is regular exactly when $F(H\times H)\subset H$. For trivial values there are no pole conditions.

Exactness of taking $G$-invariants on the presentation of the ideal $(U,V)$ by the two adjoint contractions now gives

$$
(R/(U,V))^G=P/\{x\cdot F+y\cdot H:\ F,H\in\mathcal A\},
\quad
\mathcal A=\{F\in P\otimes E:\ F(L\times L)\subset L
\text{ for every reflection hyperplane } L\}.
$$

Here each contraction uses the invariant form, a scalar multiple of the ordinary dot product. All polynomial multiples are included because $\mathcal A$ is a $P$-module. This description depends only on the signed reflection hyperplanes and therefore gives the same invariant dimensions in types B₄ and C₄.

## Finite rank calculation

For the sign character negative on just the last $h$ coordinates take the scalar monomials of bidegree $(a,b)$ with the specified parity. For vector inputs in bidegree $(a-1,b)$ or $(a,b-1)$ the parity differs at the value index $k$. Enforce the coordinate walls by retaining only monomials containing $x_k$ or $y_k$. For each pair $i<j$, equate components $i$ and $j$ after setting $(x_j,y_j)=(x_i,y_i)$. The negative pair wall follows by flipping the sign of coordinate $j$ in this eigenspace.

Let $A$ be the direct sum of all these linear equations on the two inputs. Let $T$ be their contraction $x\cdot F+y\cdot H$. If the scalar target dimension is $m$, the dimension of the quotient in this sign character is exactly

$$
m-\operatorname{rank}\begin{pmatrix} A\\ T\end{pmatrix}+
\operatorname{rank}(A),
$$

because $\dim T(\ker A)=\dim\ker A-\dim(\ker A\cap\ker T)$. The calculation uses integer row operations over $\mathbb Q$ and sums these dimensions with factors $\binom4h$ accounting for coordinate permutations. The sign-character spaces together exhaust the monomials. Exchanging the two variables gives the reflected cell $(16-c,16-r)$.
