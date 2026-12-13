# Type A principal center: flag induction through SL7

Research progress report — 13 December 2026

## 1. The result and its exact scope

**We now have a computer-assisted proof of**

\[
z_0\bigl(u_q(\mathfrak{sl}_m)\bigr)
=z_0\bigl(u_q(\mathfrak{sl}_m)\bigr)^{SL_m}
\qquad (2\le m\le7),
\]

under the standard hypotheses used in the manuscript: q has odd order `ell>m` and `gcd(ell,m)=1`, with the stated geometric identification of the principal center. The new conclusions are the complete cases SL6 and SL7. They concern every component of the principal center. [M, equation (1.1); `FLAG_INDUCTION_SL6_CERTIFICATE.json`; `FLAG_INDUCTION_SL7_CERTIFICATE.json`.]

The proof combines an audited induction on complete flag varieties with a finite, independently reconstructed list of positive Hochschild degree calculations. SL6 requires only two calculations on the SL4 flag variety. SL7 requires those two and eleven calculations on the SL5 flag variety. All thirteen have passed exact arithmetic certificates.

Applying the invariant-center dimension formula in the manuscript gives

\[
\dim z_0(\mathfrak{sl}_6)=7^5=16\,807,
\qquad
\dim z_0(\mathfrak{sl}_7)=8^6=262\,144.
\]

These numerical dimensions use Theorem 1.1 of the manuscript in addition to the invariance proof. Its Corollary 5.2 then gives normality of the **reduced isospectral commuting variety** for these sizes. The same normality conclusion for `gl_m` follows by splitting off the two scalar coordinates. [M, Theorem 1.1 and Corollary 5.2.]

| Case | Present status | Finite input |
|---|---|---|
| SL6 | Complete invariance proof | Two SL4 positive-degree calculations |
| SL7 | Complete invariance proof | Two SL4 and eleven SL5 calculations |
| SL8 | Open in this work | Nine of 68 rank-six cases certified; 59 remain |
| Arbitrary type A rank | Open in this work | Uniform positive-degree exclusions remain unproved |

The earlier direct SL6 calculations through `b=4` remain useful independent checks. The flag induction completes the full SL6 result by reducing it to much smaller flag varieties. It also provides a concrete route to SL8.

## 2. The geometric objects carrying the induction

Put

\[
Y_m=\operatorname{Fl}(\mathbb C^m),\qquad
N_m=\binom m2,\qquad M_m=T^*Y_m.
\]

The supplied note introduces a bundle `F_{r,s}(Y)` using two anticommuting odd differentials. In local coordinates its generators are

\[
\alpha_i=d_1x_i,\quad \beta_i=d_2x_i,\quad
\gamma_i=d_2d_1x_i,
\]

of bidegrees `(1,0),(0,1),(1,1)`. The alpha and beta variables are exterior; gamma is polynomial. For a coordinate change `x'=f(x)` the transition rule is

\[
\gamma'^a=J_i^a\gamma_i+
 (\partial_jJ_i^a)\beta_j\alpha_i.
\]

The Hessian term records the extension between the symmetric and exterior factors. Keeping it is essential to the cohomology calculation.

Define

\[
E_m^k(r,s)=H^{r+s-k}(Y_m,F_{r,s}),
\qquad E_m^k=\bigoplus_{r,s\ge0}E_m^k(r,s).
\]

A coordinate independent Serre pairing gives

\[
E_m^k(r,s)^\vee\simeq
H^{N_m-r-s+k}
 \bigl(M_m,\Lambda^{N_m-r+s}TM_m\bigr)^{-2(N_m-r)}.
\tag{1}
\]

The three indices on the right add to k. This matches the total Hochschild grading in Bezrukavnikov–Lachowska's comparison theorem. Consequently `(E_m^0)^vee` is the principal center, and `E_m^k=0` for negative k. [BL, Theorem 7; M, equation (1.1).]

The audit checked the coordinate change in the pairing explicitly. The substitutions `dx_i -> alpha_i`, `p_i -> partial_gamma_i`, and `dp_i -> partial_beta_i` are compatible with cotangent coordinate changes when the beta derivative is a left odd derivative. Thus (1) uses the actual bundle, including its Hessian extension. Full details appear in `FLAG_INDUCTION_THEORY_AUDIT.md`.

Two symmetries are available in each fixed degree. Reversing a flag and taking annihilators exchanges the dominant labels

\[
\lambda\longleftrightarrow
\lambda^*=(-\lambda_m,\ldots,-\lambda_1).
\]

Interchanging the two odd differentials exchanges r and s, sending gamma to minus gamma. Labels are integral dominant GL_m weights of sum zero; by convention, label lambda means the constituent `L_lambda^vee`.

## 3. Why projecting a flag reduces the problem

Project to the first line:

\[
p:Y_m\longrightarrow\mathbb P(\mathbb C^m).
\]

Let L be the tautological line and Q the quotient bundle. The fiber is `Fl(Q)`, of size `m-1`. A filtration by base differentials, followed by a filtration by the number of base gamma variables, has graded factors

\[
p^*\left(L^d\otimes\Lambda^A Q^\vee
\otimes\Lambda^B Q^\vee\otimes\operatorname{Sym}^cQ^\vee\right)
\otimes F^{\mathrm{rel}}_{r',s'},
\]

where `d=A+B+c`, `r=r'+A+c`, and `s=s'+B+c`. These are associated graded factors; a splitting is unnecessary.

For a parent occurrence `(k',nu,r',s')`, Pieri's rule adds one horizontal strip of size c and two vertical strips of sizes A and B to nu, producing mu. Borel–Weil–Bott sorts

\[
(-d,\mu)+(m-1,m-2,\ldots,0).
\]

Repeated shifted entries give zero. Otherwise, if the first entry crosses i others, the possible child label and degree are

\[
\lambda=(\mu_1-1,\ldots,\mu_i-1,\ i-d,
          \mu_{i+1},\ldots,\mu_{m-1}),
\qquad k=k'+A+B+2c-i. \tag{2}
\]

This produces an upper bound on constituents. Spectral sequence differentials can remove terms, which is why surviving candidates still require BGG calculations. [Supplied flag-induction note, Lemma 2.1; `FLAG_INDUCTION_THEORY_AUDIT.md`, Section 2.]

The key inequality is elementary. Put `t=i-d`. When t>0, the first i entries of mu are at least `t+1`, while only `d=i-t` boxes were added. At least t of those rows were untouched, so

\[
\nu_t\ge t+1. \tag{3}
\]

This turns the geometric projection into a restriction on possible highest weights.

The audited sufficient condition is the following. To prove center invariance through size M, it suffices to exclude, for every `2<=n<=M-2` and `a,b>=1` with `a+b<=n`, a constituent of `E_n^(a+b)` satisfying

\[
\lambda_a\ge a+1,
\qquad \lambda_{n+1-b}\le-b-1. \tag{4}
\]

The proof inducts on two statements: degree zero is trivial, and a label in degree k has `lambda_k<=k` for `1<=k<=m`. A hypothetical nontrivial degree-zero constituent forces a violation of the second statement in lower rank by (3). A hypothetical violation of the second statement is dualized before projecting; the negative end survives the projection, while (3) forces a positive end. These give precisely (4). Disjointness of the two ends establishes `a+b<=n`, so the argument uses only the asserted range of exclusions.

For `a=b=1`, excluding the labels in (4) is equivalent to the vanishing of the **entire torus weight space**

\[
(E_n^2)_{2\theta}=0,
\qquad \theta=(1,0,\ldots,0,-1).
\]

Indeed, a dominant zero-sum label has first entry at least two and last entry at most minus two exactly when it dominates `2theta`. The type A weight criterion then detects that weight. In ranks four and five, the exhaustive support calculation leaves only the irreducible label `2theta` to test. Rank six leaves three labels, described below.

## 4. Completeness of the finite verification

For target size M set `K_m=N_M-N_m`. Formula (2) gives `k'<=k+m-1`. Hence every parent needed for a child of degree `k<=K_m` lies within `k'<=K_(m-1)`. At each step it suffices to enumerate

\[
A+B+2c\le K_m-k'+m-1,
\qquad 0\le A,B\le m-1.
\]

Starting from the point, the cohomological degree obeys

\[
r+s-k=\sum i,
\qquad 0\le r+s-k\le N_m.
\]

Thus every retained state has `r+s<=N_M`. The enumeration is finite even when spurious states of negative k are retained. Actual negative-degree cohomology vanishes, but the implementation does not use that fact to conceal candidates. Label duality is imposed separately in each bidegree.

The independent code reconstructs the strip rules using exact integer interlacing, checks 68 Pieri dimension identities, and compares every nonsingular BWB insertion with a full sort. It starts at rank one and does not import the missing program referenced by the note. [ `FLAG_INDUCTION_SUPPORT_V1.md`; `flag_induction_support_v1_checks.json`.]

The counts of candidate pairs `(k,lambda)` after duality and before each corresponding BGG removal are:

| Target | Successive sizes | Candidate-pair counts |
|---|---|---|
| SL6 | 2,3,4,5,6 | 22,139,186,86,1 |
| SL7 | 2,3,4,5,6,7 | 31,329,710,698,260,1 |

The single final pair is `(0,0)`. These counts measure possible labels and degrees, not center dimensions. The cutoff contains every degree appearing in (4): for the required n, `K_n>=n`. Therefore the calculation verifies the full sufficient condition.

## 5. The finite BGG certificates

The complete small-rank list is below, up to exchanging r and s. Here `d=r+s-2`, and the three chain dimensions are those of the BGG multiplicity complex for `H^d(F_{r,s})` at label `2theta`.

| n | (r,s) | d | dim C^(d-1) | dim C^d | dim C^(d+1) | incoming rank | outgoing rank |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 4 | (3,3) | 4 | 6 | 3 | 0 | 3 | 0 |
| 4 | (3,4) | 5 | 26 | 4 | 0 | 4 | 0 |
| 5 | (3,4) | 5 | 12 | 8 | 0 | 8 | 0 |
| 5 | (3,5) | 6 | 76 | 26 | 4 | 22 | 4 |
| 5 | (3,6) | 7 | 180 | 58 | 5 | 53 | 5 |
| 5 | (3,7) | 8 | 272 | 59 | 4 | 55 | 4 |
| 5 | (3,8) | 9 | 239 | 44 | 4 | 40 | 4 |
| 5 | (4,4) | 6 | 141 | 60 | 10 | 50 | 10 |
| 5 | (4,5) | 7 | 574 | 212 | 24 | 188 | 24 |
| 5 | (4,6) | 8 | 1326 | 344 | 36 | 309 | 35 |
| 5 | (4,7) | 9 | 1705 | 366 | 40 | 326 | 40 |
| 5 | (5,5) | 8 | 2189 | 580 | 66 | 518 | 62 |
| 5 | (5,6) | 9 | 4251 | 950 | 112 | 838 | 112 |

Every row has incoming rank plus outgoing rank equal to its middle dimension. The certificate verifies nonzero minors of both adjacent original matrices modulo 1000003. Those give characteristic-zero lower bounds. The complex identity bounds their sum by the middle dimension, forcing exact ranks and zero cohomology. **Positive Hochschild degree does not permit the incoming rank to be inferred from negative-degree vanishing; both maps were computed.** [ `FLAG_POSITIVE_HH_CERTIFICATE.json`.]

The two SL4 inputs needed for SL6 admit particularly short integer witnesses. In the Serre-dual complexes they are injectivity statements for matrices of sizes `6x3` and `26x4`. Selected minors are

\[
\begin{pmatrix}-1&0&0\\0&16&0\\0&0&-1\end{pmatrix},
\qquad\det=16,
\]

and

\[
\begin{pmatrix}
-4&0&0&0\\
0&4&0&0\\
6&-6&6&6\\
0&0&4&0
\end{pmatrix},
\qquad\det=384.
\]

Their entries and determinants were evaluated exactly. The full matrices, selected coordinates, and bases are recorded in `FLAG_SL4_EXPLICIT_INTEGER_MINORS.json`. Thus the only differential inputs in the standalone SL6 proof have small integer witnesses.

There is also an independent construction directly from the positive-root chart action on `F_{r,s}`. It reproduces both SL4 cases and the largest SL5 row, including the exact identity `D^2=0`; the latter has middle dimension 950 and ranks 838 and 112. The SL5 BGG cache passes rational singular-vector and diamond checks. [ `flag_audit_n4_positive_F.json`; `flag_audit_n5_largest_positive_F.json`; `flag_sl5_2theta_bgg_maps.audit.json`.]

A diagnostic demonstrates why the Hessian matters. At `(n,r,s)=(4,3,3)`, omitting it lowers the incoming rank from three to two and creates a false one-dimensional cohomology class. The actual non-simple-root arrow has coefficient 16 on the displayed test vector and becomes zero when that term is omitted. This identifies a specific mechanism that could otherwise produce a false counterexample.

## 6. The precise remaining SL8 problem

With the certified lower-rank removals, the next induction step leaves only three exclusion labels on `Y_6`, all in Hochschild degree two:

| Rank-six label | Cases up to r/s exchange | Certified | Remaining |
|---|---:|---:|---:|
| (2,0,0,0,0,-2) = 2theta | 34 | 9 | 25 |
| (2,1,0,0,-1,-2) | 20 | 0 | 20 |
| (2,1,1,-1,-1,-2) | 14 | 0 | 14 |
| Total | 68 | 9 | 59 |

The complete lists are in `flag_induction_support_v1_checks.json`. The nine newly certified cases are `r=3`, `s=5,...,13` for `2theta`, together with their exchanged bidegrees:

| s | Three chain dimensions | Incoming rank | Outgoing rank |
|---:|---|---:|---:|
| 5 | 20,15,0 | 15 | 0 |
| 6 | 166,73,10 | 63 | 10 |
| 7 | 557,227,32 | 195 | 32 |
| 8 | 1251,450,66 | 389 | 61 |
| 9 | 2052,677,108 | 575 | 102 |
| 10 | 2609,778,104 | 679 | 99 |
| 11 | 2539,652,82 | 574 | 78 |
| 12 | 1897,444,56 | 392 | 52 |
| 13 | 1113,232,25 | 207 | 25 |

Each has saved exact integer matrices, exact composition zero, and original-matrix minors verified modulo 1009. The records are `flag_audit_sl6_2theta_r3_s5.json` through `flag_audit_sl6_2theta_r3_s13.json`, with matrix and basis artifacts. Their rank sums prove characteristic-zero vanishing.

Completing the remaining 59 cases with zero cohomology would prove the required degree-two exclusion and establish SL8 by the same induction. A nonzero result would invalidate this sufficient vanishing route; because the induction propagates upper bounds, it would not automatically exhibit a nontrivial SL8 center constituent.

The direct size-eight support upper bound currently permits, besides zero,

\[
\omega_2+\omega_6,\qquad
\omega_3+\omega_5,\qquad 2\omega_4.
\]

These are candidate center labels, with no occurrence asserted. They differ from the three rank-six positive-degree labels that control the induction.

## 7. Relation to the normality and flag-ADHM approaches

The earlier geometric investigation isolated the normalization defect of the reduced isospectral commuting variety X. Regularity in codimension one is available from the smooth regular-pair open set in Ginzburg's work; the outstanding uniform issue was Serre's condition `S_2`, or equivalently equality of the structure sheaf with its normal extension. Ginzburg also proves that the normalization is Cohen–Macaulay and Gorenstein. [G, Lemma 2.4.4 and main theorem in the cited arXiv version.]

Flag and Borel models remain useful because they express functions on the normalization through geometry over a flag variety. Existing resolutions, including the constructions of Charbonnel–Zaiter, do not by themselves prove that their targets are normal: the decisive statement is the equality of the pushed-forward structure sheaf with `O_X`. [CZ; `WORKING_JOURNAL.md`, flag-ADHM investigation.]

The new induction supplies that normality conclusion through size seven by the manuscript's equivalence with center invariance. It does not construct a new Nakajima quiver resolution or prove a uniform structure-sheaf pushforward theorem. Its flag projection provides a cohomological way to settle the same finite-rank obstruction.

Section 6 of the supplied note also sharpens the future geometric target. Set

\[
S=\mathbb C[X^{\mathrm{norm}}],\qquad
D=S/(X_{i1},Y_{i1}:i>1),
\]

and let eta be represented by `diag(t,1,...,1)`. This quotient imposes preservation of a fixed line. Under the manuscript identifications,

\[
z_0=z_0^G\quad\Longleftrightarrow\quad D_{>0}=0.
\]

Moreover, every homogeneous positive eta-weight element of D is nilpotent. To see this, lift it to a positive-weight element of S, take a monic integral relation over `C[X]`, and project to the relation's top weight. Every coefficient that survives has positive weight and therefore belongs to the ideal generated by `X_{i1},Y_{i1}`. A power of the lifted element vanishes in D.

The first-matrix discriminant has weight zero. On its nonvanishing open set the ordered eigenline description is smooth, so normalization adds no functions. Consequently the positive-weight part of D is discriminant-power torsion. Reducedness of D, or injectivity of discriminant multiplication on its positive-weight part, would force that part to vanish. These are explicit sufficient conditions for a uniform argument; their general validity remains to be established. [Supplied note, Proposition 6.1; `FLAG_INDUCTION_THEORY_AUDIT.md`, Section 5.]

## 8. Reproduction and next work

The standalone entry points are `verify_sl6_flag_induction.py` and `verify_sl7_flag_induction.py`. The first records exactly two actual BGG inputs and no rank-five input. The second binds the thirteen certified rows to the exhaustive support recursion. The full proof audit is `FLAG_INDUCTION_THEORY_AUDIT.md`; computation and package instructions are collected in `README_FLAG_INDUCTION.md`.

The immediate remaining computation is the 59-case rank-six list. In parallel, a uniform proof could target either the highest-weight exclusions (4) or the positive-weight nilpotence quotient above. Both now have explicit mathematical statements and concrete small-rank data against which a proposed argument can be checked.

### Sources

- [M] N. Hemelsoet, A. Lachowska, Y. Qi, *On the invariant principal block center of u_q(sl_m) and diagonal coinvariants*, supplied manuscript, 12 December 2026.
- Supplied note, *A flag induction for the principal center in type A*, extracted as `type_A_flag_induction_source.txt`.
- [BL] R. Bezrukavnikov and A. Lachowska, *The small quantum group and the Springer resolution*, [arXiv:math/0609819](https://arxiv.org/abs/math/0609819), Theorem 7.
- [G] V. Ginzburg, *Isospectral commuting variety and the Harish-Chandra D-module*, [arXiv:1002.3311v2](https://arxiv.org/html/1002.3311v2).
- [CZ] J.-Y. Charbonnel and M. Zaiter, *On the Commuting variety of a reductive Lie algebra and other related varieties*, [arXiv:1204.0377](https://arxiv.org/abs/1204.0377).
- The named JSON receipts and Python programs contain the computational evidence. No floating-point rank assertion is used.
