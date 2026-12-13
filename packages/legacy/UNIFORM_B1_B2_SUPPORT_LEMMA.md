# Uniform support bounds in the first two columns, type A

Date: 2026-12-13. This note gives a proof, not an extrapolation from finite-rank
experiments. It uses the stated T-character and BGG term identification; it does
not compute BGG differentials.

## Statement

Let m>=2, let positive roots be e_i-e_j for i<j, and write N=m(m-1)/2.
Use the character

\[
E_{a+b}^{-2a}\cong_T
\bigoplus_{s=0}^b S^s\mathfrak u\otimes
\Lambda^{b-s}\mathfrak u\otimes\Lambda^{a+s}\mathfrak n.
\]

Terms with a+s>N are zero. For the BGG complex attached to a dominant integral
highest weight lambda, its degree a-b term is a sum of the weight spaces
E[w dot lambda] with length(w)=a-b. The following statements hold for every m:

1. If b=1, a nonzero degree a-1 term requires lambda=0.
2. If b=2, a nonzero degree a-2 term requires lambda=0 or
   theta=e_1-e_m=omega_1+omega_(m-1).

For m=2, theta=2omega_1. The statements apply whenever the bidegree and indicated
cohomological degree are defined. They do not require a+b<=N or a>b. In
particular, the first statement proves G-triviality of the b=1 column by
support alone. The second only reduces every b=2 multiplicity question to the
adjoint; it does not prove adjoint vanishing.

## 1. An exact subset-transformation identity

Take a weight of the summand indexed by s:

\[
\nu=\gamma-\sum_{\alpha\in A}\alpha,
\qquad |A|=a+s.
\]

Here A is a subset of the positive roots and gamma is a sum of b positive
roots. Its b-s roots coming from the exterior factor are distinct. In
particular, when b=2 and s=0, the two roots in gamma are distinct.

Suppose nu=w dot lambda for a dominant lambda, and put ell=length(w). Define

\[
I=\{\alpha\in\Phi^+:w^{-1}\alpha\in-\Phi^+\},\qquad |I|=\ell,
\]

and the following subset of positive roots:

\[
B=w^{-1}(A\setminus I)\ \sqcup\
  \bigl(-w^{-1}(I\setminus A)\bigr).
\]

The union is disjoint: an equality between roots in its two pieces would imply
that two original positive roots are negatives of one another. The standard
rho identity gives

\[
w^{-1}\left(\rho-\sum_{\alpha\in A}\alpha\right)
 =\rho-\sum_{\beta\in B}\beta.
\]

Indeed, w^{-1}rho=rho-sum_(alpha in I)(-w^{-1}alpha); the roots in A intersect I
cancel the corresponding terms of this sum, and the other roots in A contribute
the first part of B. Thus, with gamma'=w^{-1}gamma,

\[
\boxed{\lambda=\gamma'-\sum_{\beta\in B}\beta.}
\tag{1}
\]

The cardinality is exact:

\[
\boxed{|B|=|A|-\ell+2|I\setminus A|.}
\tag{2}
\]

At the center degree ell=a-b, this becomes

\[
\boxed{|B|=b+s+2|I\setminus A|\ge b+s.}
\tag{3}
\]

Weyl action preserves distinctness. Consequently gamma' is a sum of b arbitrary
roots, and its two roots are distinct in the b=2,s=0 case. The transformed roots
are not assumed positive; positivity will follow where forced by cut bounds.

## 2. A general bound for every column

For a zero-sum vector x, write L_r(x)=x_1+...+x_r, 1<=r<m. For a positive root
e_i-e_j, L_r is 1 on the cuts i<=r<j and 0 elsewhere. For an arbitrary root it
is one of -1,0,1. Applying L_r to (1) gives

\[
L_r(\lambda)\le L_r(\gamma')\le b.
\tag{4}
\]

The weight lambda lies in the root lattice because nu and rho-w(rho) do.
Since lambda is dominant, its
coordinates are decreasing integers with sum zero. Hence

\[
\boxed{\sum_{\lambda_i>0}\lambda_i
       =\max_{1\le r<m}L_r(\lambda)\le b.}
\tag{5}
\]

This is a uniform necessary condition in every column, independent of the degree
condition. It reduces the possible dominant weights to a finite list of pairs
of partitions of integers at most b.

## 3. The b=1 column

By (5), a nonzero dominant lambda must be theta=(1,0,...,0,-1). For this weight
L_r(lambda)=1 at every cut. Since gamma' is just one root, (4) forces gamma' to
cross every cut positively: gamma'=theta. Equation (1) then forces B empty,
because positive roots have nonnegative cut values and each has at least one
strictly positive cut value. But (3) requires |B|>=1+s>=1. Contradiction.

Therefore lambda=0 is the only possible degree a-1 BGG term.

## 4. Classify the b=2 possibilities

If the positive-coordinate sum is one, lambda=theta. If it is two, there are
exactly four coordinate patterns, omitting patterns with too many entries for m:

| Pattern | Dominant coordinate vector | Minimum m |
|---|---|---:|
| Both parts concentrated | (2,0,...,0,-2) | 2 |
| Positive part concentrated | (2,0,...,0,-1,-1) | 3 |
| Negative part concentrated | (1,1,0,...,0,-2) | 3 |
| Both parts split | (1,1,0,...,0,-1,-1) | 4 |

These are, when the indicated fundamental-weight labels exist, respectively
2theta, 2omega_1+omega_(m-2), omega_2+2omega_(m-1), and
omega_2+omega_(m-2). The coordinate description handles overlaps in small rank.

Put delta=sum_(beta in B) beta=gamma'-lambda. We now bound |B| for all four
patterns. This uses individual cut coefficients of delta, not merely its total
weight or a norm bound.

### Both parts concentrated

Every cut of lambda is 2. Each of the two roots in gamma' must therefore cross
every cut positively, forcing gamma'=2theta. Thus delta=0 and B is empty.

### Positive part concentrated

The cuts of lambda are 2 through cut m-2, and 1 at cut m-1. Each root in gamma'
must cross all cuts 1,...,m-2 positively. Hence both start at 1 and end at m-1
or m. At least one must end at m. There are exactly two possibilities:

* The endpoints are m-1 and m. Then gamma'=lambda, so B is empty.
* Both endpoints are m. Then gamma'=2theta and delta=alpha_(m-1).
  The only subset of positive roots with this sum is {alpha_(m-1)}, so |B|=1.

The second possibility repeats the same root theta. If the two roots are
distinct, only the first possibility remains, and |B|=0.

### Negative part concentrated

The argument with the coordinate order reversed gives delta=0 or alpha_1.
Thus |B|<=1; the equality case again requires gamma'=2theta. With distinct
roots, |B|=0.

### Both parts split

Here m>=4. The cut coefficients of lambda are 1 at the first and last cut, and
2 at cuts 2,...,m-2. Both roots in gamma' must cross all the middle cuts
positively. Thus each starts at 1 or 2 and ends at m-1 or m. If u is the number
starting at 1 and v is the number ending at m, the endpoint cut inequalities
force u,v in {1,2}. Therefore

\[
\delta=(u-1)\alpha_1+(v-1)\alpha_{m-1}.
\]

Every positive root is a consecutive interval of simple roots. All middle cut
coefficients of delta vanish, so no root of B can cross a middle cut. The only
possible members of B are alpha_1 and alpha_(m-1), with the indicated
coefficients. In particular |B|<=2. Equality requires u=v=2, which forces both
roots in gamma' to be theta. Therefore distinct roots imply |B|<=1.

## 5. Compare with the required cardinality

For every non-adjoint, nonzero pattern in the b=2 list, the preceding analysis
shows:

* If s=0, the roots in gamma' are distinct, so |B|<=1.
* If s=1 or s=2, repetitions are allowed, but |B|<=2.

Equation (3), however, requires respectively |B|>=2, |B|>=3, or |B|>=4. All
three cases are impossible. This proves the b=2 statement.

## Consequences and precise limits

The support reduction to the adjoint in column b=2 is uniform in m. Future
rank-seven or rank-eight calculations in that column need only compute the
adjoint BGG complexes; no other nontrivial representation can occur there.
The proof does not establish adjoint vanishing and therefore does not prove
the equality of the full center with its invariants in any new rank.

The diagonal a=b=2 is included in the support theorem, but the adjoint is not
excluded there: for SL6, its degree-zero term has dimension 52. Separate
differential or geometric input is needed for diagonal vanishing.

## Independent computational checks

The standalone `typeA_support_audit.py` exhaustively confirms the stated b1/b2
support conclusions for SL6 and SL7, using exact integer character arithmetic
and complete dominant inversion. The SL7 calculation took 26.28 seconds:

* b1: only lambda=0 for a=2,...,20 in the Lefschetz half.
* b2: only 0 and theta for a=3,...,16; only 0 for a=17,18,19.

These checks support the proof but are not used by it.
