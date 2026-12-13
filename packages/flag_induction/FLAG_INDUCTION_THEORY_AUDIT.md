# Audit of the flag induction for the principal center in type A

Date: 13 December 2026.

## Verdict and scope

**The mathematical reduction in Sections 1–3 of the supplied note is valid.** In particular, the Hessian term in the definition of `F_{r,s}` gives the claimed coordinate independent Serre pairing; the filtration for projection to the first line gives the stated Pieri and Borel–Weil–Bott necessary conditions; and the two assertions used in Theorem 3.1 close the induction. I found no missing vanishing theorem or unjustified splitting in these arguments.

The finite cutoff in Section 4 is also valid. It bounds all bidegrees needed for the asserted exclusions, not just a chosen sample of center degrees. Retaining spurious states of negative Hochschild degree is conservative and does not compromise finiteness or completeness.

Section 6 gives a valid additional criterion, **conditional on the identifications and normality equivalence in the supplied manuscript**. Its nilpotence assertion is proved below. It does not itself prove that the relevant quotient is reduced or that the discriminant acts injectively.

This audit proves the mathematical premises. Numerical ranks and exhaustive support generation have separate receipts:

- `FLAG_POSITIVE_HH_CERTIFICATE.json` and `.txt`: the thirteen positive Hochschild degree calculations, with both adjacent maps certified.
- `flag_induction_support_v1.py` and `.json`: an independent implementation of the Pieri/BWB support recursion.
- `FLAG_INDUCTION_SL7_CERTIFICATE.json` and `.txt`: the combined finite verification.

The theory audit did **not** assume the conclusion for SL6 or SL7. Once the separate support and rank certificates pass, the deduction through SL7 follows from the proof below. No conclusion for SL8 is supplied by those certificates.

Audited source: `type_A_flag_induction_source.txt`, SHA-256
`0a0298e637481302d9f899766770a11386773b59a2419dfe5e8cceea6c20b8e0`.

The underlying manuscript is `manuscript_extracted.txt`, SHA-256
`e54746f2341abb568abc9c57065510b48f0c0c6d6bf6fde6699bec70c24df2c4`.

Throughout, the ground field is C. Write `Y_m = Fl(C^m)` and `N_m = m(m-1)/2`. A label `lambda` denotes the constituent `L_lambda(C^m)^vee`, as in the supplied note.

## 1. The double differential bundle and its symmetries

### 1.1 Construction and the Hessian

In a coordinate chart of a smooth variety Y, use odd variables `alpha_i, beta_i` and even variables `gamma_i`, of bidegrees `(1,0), (0,1), (1,1)`. All odd variables anticommute with one another. The two odd derivations are determined by

\[
d_1x_i=\alpha_i,\quad d_2x_i=\beta_i,\quad
d_2\alpha_i=\gamma_i,\quad d_1\beta_i=-\gamma_i,
\]

with `d_1 alpha = d_2 beta = d_1 gamma = d_2 gamma = 0`.

They square to zero and anticommute. Consequently applying them to an ordinary coordinate change `x'=f(x)` gives

\[
\alpha'^a=J_i^a\alpha_i,\qquad
\beta'^a=J_i^a\beta_i,\qquad
\gamma'^a=J_i^a\gamma_i+
\partial_jJ_i^a\,\beta_j\alpha_i.
\]

The chain rule proves the cocycle condition, including the Hessian term. This is therefore a functorial sheaf of bigraded algebras. Its piece `F_{r,s}` is locally free of finite rank: a basis consists of monomials with `c` gamma factors, `r-c` distinct alpha factors, and `s-c` distinct beta factors. There are finitely many possible c, and the two exterior degrees lie between zero and `dim Y`.

Filtering by the number of gamma factors is useful but does not discard the Hessian from the original bundle. The associated graded is

\[
\operatorname{gr}F_{r,s}
=\bigoplus_c \operatorname{Sym}^c\Omega_Y^1
 \otimes\Lambda^{r-c}\Omega_Y^1
 \otimes\Lambda^{s-c}\Omega_Y^1.
\]

This is an associated graded description, not an asserted splitting of `F_{r,s}`.

### 1.2 The precise coordinate calculation for the pairing

Let `K=J^{-1}`. The ordinary cotangent coordinates transform by

\[
p'_a=K_a^j p_j,\qquad
dp'_a=K_a^jdp_j+(\partial_iK_a^j)p_jdx_i.
\]

The derivatives in the note must be **left odd derivatives**. Holding `x, alpha', gamma'` fixed while differentiating with respect to `beta'_a` gives

\[
\frac{\partial\gamma_j}{\partial\beta'_a}
=-K_b^j(\partial_lJ_i^b)K_a^l\alpha_i
=(\partial_iK_a^j)\alpha_i.
\]

Here equality of mixed partial derivatives and differentiation of `KJ=1` supply the last equality. Therefore

\[
\partial_{\beta'_a}
=K_a^j\partial_{\beta_j}
 +(\partial_iK_a^j)\alpha_i\partial_{\gamma_j},
\qquad
\partial_{\gamma'_a}=K_a^j\partial_{\gamma_j}.
\]

These are exactly the transformation rules needed for

\[
dx_i\longmapsto\text{multiplication by }\alpha_i,
\quad p_i\longmapsto\partial_{\gamma_i},
\quad dp_i\longmapsto\partial_{\beta_i}.
\]

This assignment respects the supercommutation relations: the alpha multiplications and beta derivatives are odd and anticommute, while the gamma derivatives are even. It defines an action of the local algebra of differential forms on the cotangent bundle. The preceding calculation makes that action coordinate independent.

The ideal generated by beta and gamma is invariant under coordinate changes. Quotienting by it, then taking exterior alpha degree N, is consequently a global map to `omega_Y`. This proves that the pairing in the note is defined globally, not just in a chart.

To check the indices and perfection, pair an `F_{r,s}` monomial

\[
\gamma^{\mathbf c}\alpha_A\beta_B,
\qquad |\mathbf c|=c,\quad |A|=r-c,\quad |B|=s-c,
\]

with

\[
p^{\mathbf c}\,dx_{A^c}\,dp_B.
\]

The latter has form degree

\[
N-|A|+|B|=N-r+s
\]

and weight `2(c+|B|)=2s`, when a fiber coordinate has weight two. Their pairing is a nonzero sign times `product_i c_i!`. These monomial pairings give square invertible blocks over C. Thus

\[
F_{r,s}(Y)
\simeq
\left((\pi_*\Omega_{T^*Y}^{N-r+s})^{2s}\right)^\vee
\otimes\omega_Y. \tag{A1}
\]

The pairing is perfect over C; the factorials mean one should not describe the ordinary monomial bases as integrally dual without a divided power normalization. The argument in the note needs only characteristic zero perfection.

### 1.3 Serre duality and the total Hochschild degree

Apply Serre duality to (A1), and use that the cotangent projection is affine. If

\[
E_m^k(r,s)=H^{r+s-k}(Y_m,F_{r,s}),
\]

then

\[
E_m^k(r,s)^\vee
\simeq
H^{N_m-r-s+k}(T^*Y_m,
 \Omega^{N_m-r+s})^{2s}.
\]

The symplectic form has weight two. Identifying a j-vector with a j-form therefore adds weight `2j`, giving

\[
E_m^k(r,s)^\vee
\simeq
H^{N_m-r-s+k}(T^*Y_m,
 \Lambda^{N_m-r+s}T)^{-2(N_m-r)}. \tag{A2}
\]

The cohomological, exterior, and weight indices on the right add to k.

There is no omitted range in this parametrization. A monomial differential form can have c polynomial fiber factors, u horizontal differentials, and v vertical differentials. It then has `j=u+v`, `s=c+v`, and

\[
r=N_m+s-j=N_m+c-u\ge0.
\]

Conversely those data correspond to `N_m-u` alpha factors, v beta factors, and c gamma factors. Thus (A2) accounts for every geometric summand in the total Hochschild cohomology formula of Bezrukavnikov–Lachowska, Theorem 7 [BL]. In the grading convention of the supplied manuscript, this gives `(E_m^0)^vee = z_0` as G-modules and `E_m^k=0` for k<0. The latter conclusion follows because the Hochschild cohomology of an ordinary algebra has no negative degrees.

There is a small point about lower ranks worth making explicit. The root order used for a fixed SL_m need not be coprime to every smaller n. To prove the geometric assertion `E_n^k=0` for k<0, choose any auxiliary admissible root order for SL_n. The bundles and their cohomology are independent of this choice. No simultaneous coprimality hypothesis on the original root order is required.

An elementary additional bound follows from cohomological dimension:

\[
E_m^k(r,s)\ne0\quad\Longrightarrow\quad
0\le r+s-k\le N_m. \tag{A3}
\]

In particular every fixed total degree k has only finitely many bidegrees. For positive k it is possible that `r>N_m`; (A2) remains valid then. No unmentioned assumption `r<=N_m` is used in the induction.

### 1.4 Central character, duality, and swapping the two degrees

Scalar matrices act identically on the flag variety and on its functorially constructed double differential algebra. Every constituent is therefore a rational GL_m-module with trivial central character. Its dominant integral label satisfies `sum lambda_i=0`.

After identifying the vector space with its dual, reversal of a complete flag followed by taking annihilators gives an automorphism of the flag variety equivariant for `g -> (g^{-1})^T`. Functoriality of `F_{r,s}` yields the label symmetry

\[
\lambda\longleftrightarrow
\lambda^*=(-\lambda_m,\ldots,-\lambda_1)
\]

in each fixed `(k,r,s)`. This does not change the bidegree or the cohomological degree.

Interchanging the two odd derivations sends `alpha <-> beta` and `gamma -> -gamma`. It gives a G-equivariant isomorphism `F_{r,s} -> F_{s,r}`, hence the claimed symmetry in r and s. The minus sign on gamma is required by anticommutation and is harmless for the resulting cohomology isomorphism.

## 2. Projection to the first line

### 2.1 The two filtrations

Let `p:Y_m -> P(C^m)` be the first-line projection, and use coordinates `(x,y)` with x on the base and y along the fiber. Give `alpha_x,beta_x` base degree one, `gamma_x` base degree two, and all vertical letters base degree zero.

For an adapted coordinate change `x'=f(x), y'=g(x,y)`:

- the base letters transform into terms of the same base degree;
- the terms of base degree zero in a transformed vertical alpha or beta are its relative first differential;
- the terms of base degree zero in a transformed vertical gamma are its relative first differential plus the vertical Hessian;
- all mixed terms have strictly larger base degree.

Thus the decreasing filtration by base degree is invariant. Its associated graded is the product of the pulled-back base double differential algebra and the relative double differential algebra. Vertical coordinate dependence of the transition functions causes no difficulty: it remains precisely in the relative factor.

Filter the base factor further by its number of gamma variables. Since

\[
\Omega^1_{\mathbb P}=L\otimes Q^\vee,
\]

the resulting finite filtration has graded factors

\[
p^*\left(
 L^{A+B+c}\otimes\Lambda^A Q^\vee
 \otimes\Lambda^B Q^\vee\otimes\operatorname{Sym}^c Q^\vee
\right)\otimes F^{\mathrm{rel}}_{r',s'}, \tag{A4}
\]

where `r=r'+A+c` and `s=s'+B+c`. Necessarily `0<=A,B<=m-1` and `c>=0`.

The distinction between `d=A+B+c` and the total bidegree increase `d+c=A+B+2c` is correct: a gamma is one covector in the second associated graded but contributes one to each of the two degrees.

### 2.2 Direct images and constituents

The fibration is `Fl(Q)`. On an open set where Q is trivial, its relative double differential bundle is the product bundle with fiber `F_{r',s'}(Y_{m-1})`. Its higher direct images are consequently the vector bundles associated to

\[
H^q(Y_{m-1},F_{r',s'})
\]

under the frame bundle of Q. These descriptions glue functorially. The kernel of the stabilizer action on `V/L` acts identically on the relative flag and its double differential bundle, so there is no extra L-character or unipotent action in the relative cohomology.

Suppose its constituent has label nu and degree `k'=r'+s'-q`. Tensoring (A4) and using Pieri gives a dominant rational GL_(m-1) label mu obtained from nu by one horizontal strip of size c and two vertical strips of sizes A and B. A common determinant twist reduces this statement to the ordinary partition version of Pieri. In particular

\[
\mu_j\ge\nu_j,\qquad
\sum_j(\mu_j-\nu_j)=d,\qquad \sum_j\mu_j=d. \tag{A5}
\]

All sheaf filtrations here are finite. Their cohomology and the Leray spectral sequence are G-equivariant. Hence an irreducible in the desired cohomology must occur in one of the resulting terms of total cohomological degree q+i. Extension or spectral sequence differentials can remove possible constituents but cannot introduce a constituent absent from those terms. Degeneration of either spectral sequence is unnecessary.

### 2.3 The Borel–Weil–Bott calculation

The base bundle is `L^d tensor L_mu(Q)^vee`. Its BWB shifted sequence is

\[
(-d,\mu_1,\ldots,\mu_{m-1})
 +(m-1,m-2,\ldots,0).
\]

The last `m-1` entries are already strictly decreasing. The first equals the jth of these entries exactly when `mu_j+d=j`; in that case the cohomology vanishes. Otherwise precisely

\[
i=\#\{j:\mu_j+d>j\}
\]

entries cross the first entry. They form an initial segment because `mu_j+d-j` is strictly decreasing. Sorting and subtracting the GL_m rho gives

\[
\lambda=(\mu_1-1,\ldots,\mu_i-1,\ i-d,
          \mu_{i+1},\ldots,\mu_{m-1}) \tag{A6}
\]

in cohomological degree i. This is precisely the projective homogeneous bundle form of Borel–Weil–Bott [Bott]. The sum of (A6) is zero, as required. Equating total cohomological degrees gives

\[
k=k'+d+c-i. \tag{A7}
\]

Thus Lemma 2.1 is proved as a necessary-condition statement. It does not assert that every listed term survives.

### 2.4 The untouched-row inequality

Put `t=i-d`. If t>0, then `i>=1`, and the crossing criterion gives `mu_i>=t+1`. All of the first i rows of mu are therefore at least `t+1`.

Only `d=i-t` boxes were added, counting all three strips. At most d of those first i rows received any box. At least t of them were unchanged, so nu has at least t entries at least `t+1`. Dominance of nu implies

\[
\nu_t\ge t+1. \tag{A8}
\]

This argument remains valid for rational highest weights: subtracting a common determinant twist does not change the row increments or which rows are unchanged. It also proves the useful implicit bounds `t<=i<=m-1`.

## 3. A complete proof of the induction in Theorem 3.1

Let C_m mean that `E_m^0` is a trivial representation. Let P_m mean that every label in `E_m^k` satisfies `lambda_k<=k` for each `1<=k<=m`. At m=1 only `E_1^0(0,0)=C` is nonzero, so both assertions hold.

### 3.1 From C_(m-1) and P_(m-1) to C_m

Apply Lemma 2.1 to an actual constituent of `E_m^0`. Its actual parent has `k'>=0` by negative Hochschild vanishing. Equations (A6)–(A7) give

\[
t=k'+c.
\]

If `k'>0`, then `0<k'<=t<=m-1`, so P_(m-1) applies at that precise index. By (A8) and dominance,

\[
\nu_{k'}\ge\nu_t\ge t+1>k',
\]

a contradiction.

If `k'=0`, C_(m-1) gives `nu=0`. Consequently mu is a partition of d and `t=c`. If i>0, its first i rows are each at least `c+1`, whence

\[
d\ge i(c+1),\qquad d=i-c.
\]

These inequalities force c=0. Then d=i and `mu=(1^i,0^(m-1-i))`. If i=0, the equality `-d=c` forces d=c=0. In either event (A6) gives `lambda=0`. This proves C_m.

### 3.2 From the same hypotheses and the lower-rank exclusion to P_m

Suppose that an actual constituent of `E_m^k`, `1<=k<=m`, has `lambda_k>=k+1`. Its dual label also occurs and has its last k entries at most `-k-1`.

Apply Lemma 2.1 to this dual label. Since the actual parent degree is nonnegative,

\[
k'=k+t-c\ge0\quad\Longrightarrow\quad t\ge-k.
\]

The inserted entry t is strictly greater than every one of the final k entries. It precedes all of them. This also shows `k<=m-1`; the case k=m cannot occur. Those final k entries lie after the insertion in (A6), so they pass unchanged to the final k entries of mu. Removing the Pieri boxes only decreases individual entries. The last k entries of nu are therefore at most `-k-1`.

There are three possibilities.

1. If `k'=0`, this contradicts C_(m-1).
2. If `1<=k'<=k`, the first k entries of `nu^*` are at least `k+1`. Thus `(nu^*)_(k')>=k+1>k'`, contradicting P_(m-1). Its use is legitimate because duality holds in the same parent degree and `k'<=m-1`.
3. If `k'>k`, put `a=k'-k` and `b=k`. Then `t=a+c>=a>0`. Inequality (A8), followed by dominance, gives `nu_a>=nu_t>=t+1>=a+1`. The last b entries are at most `-b-1`. These positive and negative sets of entries cannot overlap, so `a+b<=m-1`. Hence this is exactly a forbidden constituent of `E_(m-1)^(a+b)` in (3.1).

The third case is not using the exclusion outside its stated range: disjointness of the two blocks establishes that range before the exclusion is invoked. All three cases are impossible, proving P_m.

### 3.3 Endpoints of the induction

At lower rank n=1 the exclusion is vacuous, since there are no positive a,b with `a+b<=1`. Thus C_2 and P_2 follow from the base case without an extra assumption. Iterating the two steps gives P_m for `m<=M-1`, using only exclusions at `n<=M-2`; the first step then gives C_M. Finally (A2) in degree zero identifies this with `z_0=z_0^G` under the stated quantum group hypotheses.

This proof needs no normality theorem, no diagonal H^0 vanishing theorem, and no estimate inferred from the desired center invariance.

## 4. The first exclusion and the finite calculation

### 4.1 Why the first exclusion is an entire torus weight space

Let `theta=(1,0,...,0,-1)`. For a dominant integral zero-sum label lambda, set `S_j=lambda_1+...+lambda_j`. Dominance makes the sequence S_j discretely concave. The inequalities for `a=b=1` are equivalent to `S_1>=2` and `S_(n-1)>=2`; concavity gives `S_j>=2` for every `1<=j<n`.

These are precisely the dominance inequalities `lambda>=2theta`. After a common determinant twist, the ordinary type A weight criterion, equivalently positivity of Kostka numbers, says this is equivalent to `2theta` being a weight of `L_lambda`. The dual label convention causes no problem: `-2theta` is Weyl-conjugate to `2theta`, and a finite-dimensional representation's weight multiplicities are Weyl-invariant. Equivalently one may use the separately proved label-duality symmetry.

Thus the degree-two exclusion is equivalent to

\[
(E_n^2)_{2\theta}=0.
\]

It is not, in general, enough to compute just the multiplicity of the irreducible with highest weight `2theta`. The support enumeration is what makes that single multiplicity sufficient in ranks four and five: it rules out every other dominant label meeting the exclusion first. In rank six the three listed labels all have to be addressed, or the entire torus weight space has to be proved zero by another method.

### 4.2 Completeness of the degree cutoff

Fix the final size M and put `K_m=N_M-N_m`. Equation (A7) implies

\[
k'\le k+m-1.
\]

Every actual state at rank m with `k<=K_m` therefore has an actual parent with

\[
k'\le K_m+m-1=K_{m-1}.
\]

Induction down to rank one proves that truncating at `k<=K_m` loses none of the states relevant to final degree zero. It also loses no state of any intermediate degree at most K_m. At the generation step, (A7) gives the finite bound

\[
A+B+2c\le K_m-k'+m-1.
\]

Together with `0<=A,B<=m-1`, this gives finitely many possible strips for every parent.

There is an especially direct invariant of this recursion. Starting from the point,

\[
q_m=r+s-k=q_{m-1}+i.
\]

Since `0<=i<=m-1`, **every generated candidate**, including a false candidate of negative k, satisfies

\[
0\le r+s-k\le N_m,\qquad
k\ge-N_m,
\qquad r+s\le N_m+K_m=N_M.
\]

Thus retaining negative-degree candidates creates no infinite tail. Discarding actual negative-degree states would also be justified, but retaining them is a safe enlargement and agrees with the described reproduction.

At a fixed `(k,r,s)`, an actual label and its dual must both occur. Intersecting candidate bidegree sets for the two labels is therefore a valid pruning rule. The same holds for the r/s swap if used. These intersections must be made in the same bidegrees, rather than merely retaining a dual label seen somewhere else.

For M=7 and every `2<=n<=5`, one has `K_n>=n`. Since each exclusion in Theorem 3.1 has degree `a+b<=n`, all of those exclusions lie within the enumerated range. The cutoff therefore covers the full hypothesis of the theorem. The proof does not silently replace that hypothesis with a partial low-degree sample.

### 4.3 What the computational receipts establish

The independent support recursion reports the candidate-pair counts

\[
31,\ 329,\ 710,\ 698,\ 260,\ 1
\]

at ranks two through seven before the corresponding BGG removals. The only exclusion candidates through rank five are the stated degree-two `2theta` labels in ranks four and five. Their complete surviving bidegree lists, with the r/s symmetry, are exactly the thirteen rows in `FLAG_POSITIVE_HH_CERTIFICATE.txt`.

For each row, the separate certificate checks lower rank bounds for **both** adjacent differentials over the prime field with p=1000003. The sum equals the middle dimension. For a genuine rational complex, rank cannot decrease in passing from a nonzero modular minor to characteristic zero, while the two rational ranks sum to at most the middle dimension. Hence both are exact and the required cohomology is zero. In positive Hochschild degree it would be invalid to infer the incoming rank from negative-Hochschild exactness; the new certificate does not do so.

Together with completeness of the support enumeration, these finite receipts meet the hypothesis proved sufficient in Section 3. The mathematical consequence through SL7 is therefore justified under the manuscript's starting identification. This audit does not supply or assume the uncomputed rank-six exclusions needed for SL8.

## 5. Audit of the scheme and nilpotence criterion

Let `A=C[X]`, `S=C[X^norm]`, `R=C[g^2]`, and use the map and the zero-fiber identification of the supplied manuscript. The normalization is finite, so S is integral over A. The manuscript describes A as generated by the two matrices' coordinates and ordered Cartan coordinates; the latter are G-invariant.

Let eta be the PGL_m cocharacter represented by `diag(t,1,...,1)`. With inverse pullback on functions, the matrix coordinates of positive eta-weight are exactly `X_i1,Y_i1` for i>1. They have weight +1. The first-row off-diagonal coordinates have weight -1, and all remaining matrix coordinates and Cartan coordinates have weight zero. Put

\[
J=(X_{i1},Y_{i1}:i>1)\subset A,\qquad
I=JS\subset S,\qquad D=S/I.
\]

These ideals are eta-stable; they need not be G-stable.

### 5.1 Equivalence with triviality of the principal center

If `z_0=z_0^G`, manuscript Corollary 5.2 gives `S=A`. Then D is generated by coordinates of weights zero and -1, so `D_{>0}=0`.

Conversely, `I` is contained in `R_+S`, because all its generators are matrix coordinates vanishing at the origin. There is an eta-equivariant surjection

\[
D\longrightarrow DF_m=S/R_+S.
\]

Taking a weight space for a torus is exact. Thus `D_{>0}=0` implies `(DF_m)_{>0}=0`. The target is a rational PGL_m representation. In any nontrivial irreducible constituent, the dominant integral highest weight has sum zero and positive first entry. Its highest weight vector therefore has positive eta-weight. Complete reducibility rules out every nontrivial constituent of DF_m. Manuscript Theorem 4.1 then implies `z_0=z_0^G`.

The fact that D is not generally a G-module does not invalidate this argument: G is used only on its quotient DF_m.

### 5.2 Every positive-weight homogeneous element is nilpotent

Take `f in S` of eta-weight w>0 and a monic integral relation

\[
f^h+a_1f^{h-1}+\cdots+a_h=0,
\qquad a_j\in A.
\]

Project the equation to eta-weight hw. Only the weight-jw component of a_j contributes to its jth term. Every positive-weight element of A belongs to J: lift it to the polynomial algebra in matrix and Cartan coordinates, project that lift to its positive weight, and observe that each monomial of positive weight contains a positive-weight matrix coordinate. Consequently the projected relation gives `f^h in JS=I`.

Every homogeneous element of D lifts to an S-vector of the same weight, because the quotient is torus-equivariant and the weight decomposition is exact. Its class is therefore nilpotent. This proves the note's assertion without assuming reducedness of D or normality of X.

### 5.3 The discriminant target

Let `Delta_X` be the discriminant of the first matrix. It has eta-weight zero. Over `Delta_X != 0`, an ordered spectrum gives an ordered direct-sum decomposition into eigenspaces, and the second matrix is diagonal in that decomposition. The reduced isospectral open set is

\[
(G/T)\times\mathfrak h_{\mathrm{reg}}\times\mathfrak h.
\]

The inverse description is algebraic, using the eigenprojectors with denominators `x_i-x_j`. This open set is smooth and hence normal. Normalization therefore makes no change there:

\[
S[\Delta_X^{-1}]=A[\Delta_X^{-1}].
\]

After quotienting by I, the localized ring has only nonpositive eta-weights. Hence every element of `D_{>0}` is annihilated by some power of `Delta_X`. The following implications in the note are valid:

- If multiplication by `Delta_X` is injective on the positive-weight part, that part is zero.
- Injectivity on all of D is a stronger sufficient condition.
- If D is reduced, the nilpotence proof already forces `D_{>0}=0`.

None of these sufficient conditions follows merely from normality of S. Quotients of normal rings can have nilpotents, and reduction of a commuting scheme does not determine the scheme structure of this particular inverse image in the ordered normalization. The note correctly presents these as further targets.

## 6. Clarifications recommended for a polished proof

No mathematical repair to Sections 1–3 is required. The following explicit sentences would make the proof easier to audit:

1. Specify left odd derivatives and note that the coordinate pairing is perfect over characteristic zero; include the one-line inverse-Jacobian calculation in Section 1.
2. State that the two filtrations give associated graded factors and that no equivariant splitting or spectral sequence degeneration is assumed.
3. In the first induction step, record `k'<=t<=m-1` before invoking P_(m-1).
4. In the second step, record that the inserted entry precedes the last k entries, forcing `k<=m-1`, and that disjointness forces `k'=a+b<=m-1` before using the exclusion.
5. Explain that lower-rank negative Hochschild vanishing can be proved with independently chosen admissible root orders.
6. Add the invariant `r+s-k=sum i` and the bound `r+s<=N_M` to the finite-enumeration proof.
7. Distinguish the irreducible `2theta` multiplicity from the entire `2theta` torus weight space; the support enumeration is the reason one multiplicity suffices at n=4,5.
8. Keep the SL8 statement explicitly open until all its rank-six positive-degree exclusions have a proof or certificates.

## References and dependency boundary

- Supplied research note: *A flag induction for the principal center in type A*, Sections 1–6, extracted in `type_A_flag_induction_source.txt`.
- Supplied manuscript: N. Hemelsoet, A. Lachowska, Y. Qi, *On the invariant principal block center of u_q(sl_m) and diagonal coinvariants*, 12 December 2026. The present audit uses its equation (1.1), Theorem 4.1, and Corollary 5.2 as stated; it is not a new audit of their full proofs.
- [BL] R. Bezrukavnikov and A. Lachowska, *The small quantum group and the Springer resolution*, Theorem 7 and Corollary 9, [arXiv:math/0609819](https://arxiv.org/pdf/math/0609819). The assumptions on the root order are in Section 1.2.
- [Bott] R. Bott, *Homogeneous Vector Bundles*, Annals of Mathematics 66 (1957), 203–248, [published article](https://www.jstor.org/stable/1969996). Only the standard homogeneous-bundle Borel–Weil–Bott theorem is invoked; its specialization to the sequence needed here is calculated explicitly above.

The Pieri identities and the type A highest-weight/weight criterion are the classical character identities used in the note; their exact inequalities and their role in this proof are set out above. No assertion about recent normality results for the ordinary commuting scheme is needed for the induction or for the proof of Proposition 6.1.
