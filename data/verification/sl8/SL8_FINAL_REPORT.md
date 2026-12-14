# The SL8 case is proved

## Result and scope

The complete 68-case certificate passes. Under the geometric comparison and root-of-unity hypotheses in the supplied manuscript, the principal-block center satisfies

\[
z_0(\mathfrak{sl}_8)=z_0(\mathfrak{sl}_8)^{SL_8}.
\]

For this size the quantum parameter has odd order \(\ell>8\); the manuscript's coprimality condition is then automatic. Together with the previously certified cases, the result is established for sizes 2 through 8, with the manuscript's respective root-of-unity hypotheses at each size. This is an exact computer-assisted proof using integer matrices and certified nonzero minors. The statement for arbitrary type A remains open in this project.

The definitive machine-readable result is `FLAG_INDUCTION_SL8_CERTIFICATE.json`. It records all 68 distinct obligations, freshly rechecks their original minors, recomputes the complete required character dimensions, and only then runs the support induction with those vanishings certified. Both unresolved and rejected lists are empty. The companion `FLAG_SL8_VERIFIED_SUPPORT.json` contains the exhaustive support propagation.

## 1. Why calculations on flags in C^6 settle SL8

Write \(Y_m=\operatorname{Fl}(\mathbb C^m)\) and \(N_m=\binom m2\). The double differential bundles \(F_{r,s}\) have two exterior sets of generators of bidegrees \((1,0)\) and \((0,1)\), and symmetric generators of bidegree \((1,1)\). Their Borel action includes the Hessian gluing term. Set

\[
E_m^k(r,s)=H^{r+s-k}(Y_m,F_{r,s}),\qquad E_m^k=\bigoplus_{r,s\ge0}E_m^k(r,s).
\]

The flag-induction note identifies \((E_m^0)^\vee\) with the center as a group representation. In its label convention, a highest-weight label \(\lambda\) means the constituent \(L_\lambda^\vee\) in the cohomology of \(F\).

The sufficient criterion in Theorem 3.1 of that note excludes, for \(2\le n\le M-2\), every label of \(E_n^{a+b}\) satisfying

\[
a,b\ge1,\quad a+b\le n,\quad
\lambda_a\ge a+1,\quad \lambda_{n+1-b}\le-b-1.
\]

The completed SL7 proof supplies the required lower-size exclusions: two size-four and eleven size-five BGG calculations. At M=8 the only additional candidates are three size-six labels in Hochschild degree two. The complete lists below contain 68 cases indexed by highest weight and bidegree, counted up to exchanging r and s. Across the three labels there are 34 distinct unordered bidegrees.

| Label | Bidegrees with r≤s | Count |
|---|---|---:|
| (2,0,0,0,0,−2) | r=3, s=5..13; r=4, s=4..12; r=5, s=5..11; r=6, s=6..10; r=7, s=7..9; r=8, s=8 | 34 |
| (2,1,0,0,−1,−2) | r=4, s=4..11; r=5, s=5..10; r=6, s=6..9; r=7, s=7..8 | 20 |
| (2,1,1,−1,−1,−2) | r=4, s=6..10; r=5, s=5..9; r=6, s=6..8; r=7, s=7 | 14 |

The third label is \(\theta+2\omega_3\), with Dynkin coordinates (1,0,2,0,1). One historical cache filename contains `2theta_2omega3`; its stored highest weight is correct, and the filename is retained to preserve certificate hashes.

These three families exhaust the support exclusions. In particular, checking only the irreducible with highest weight \(2\theta\) would not suffice to exclude the entire torus weight space at \(2\theta\). The additional two families are included for that reason. Bidegree exchange supplies the pairs with s<r.

## 2. A noncircular exact-tail lemma

For a fixed label and bidegree put d=r+s−2 and let \(C^\bullet\) be the actual BGG multiplicity complex. The already established lower-size proof gives both \(C_6\), triviality of \(E_6^0\), and \(P_6\), the bound \(\lambda_k\le k\) for labels in \(E_6^k\), 1≤k≤6. Each of the three new labels has first coordinate 2. Thus it is already absent from \(E_6^1\), independently of the new degree-two calculations. It is also absent from \(E_6^0\), and all negative Hochschild degrees vanish.

It follows that the multiplicity complex is exact in every cohomological degree j>d. Since \(\dim Y_6=15\), this determines its outgoing rational rank:

\[
R_{\mathrm{out}}=\sum_{j=d+1}^{15}(-1)^{j-d-1}\dim C^j,
\qquad T=\dim C^d-R_{\mathrm{out}}.
\]

The lemma and its precise lower-size dependencies are recorded in `FLAG_SL6_HH2_TAIL_EXACTNESS.md` and its authenticated JSON receipt. No size-six HH2 vanishing, SL8 conclusion, or unsupported Euler-characteristic cancellation is used as a premise.

For the smaller cases both adjacent differentials were constructed, and their composition was checked to be zero over the integers. For the larger cases the proved tail gives the outgoing rank, so only the incoming matrix is required. Every tail dimension is recomputed by the aggregate verifier from the character

\[
\sum_{r,s\ge0}\operatorname{ch}_T(F_{r,s})u^rv^s
=\prod_{\alpha>0}\frac{(1+u e^\alpha)(1+v e^\alpha)}{1-uv e^\alpha}.
\]

The symmetric generator has torus weight α, and contributes one to each bidegree. The complete matrix uses the actual module action with its Hessian term, rather than just the associated graded character.

## 3. Why finite-field minors prove rational vanishing

The incoming BGG differential is saved as an integer matrix in explicit original bases. For each case the certificate exhibits a square minor of size T whose determinant is nonzero modulo a prime. Its integer determinant is therefore nonzero, so the incoming rational rank is at least T. Because this is a genuine BGG complex, its image lies in the outgoing kernel, which has dimension T by the preceding lemma. The rank is consequently exactly T and

\[
H^d(C^\bullet)=0.
\]

This is a deterministic implication from a checked certificate. It does not assume that a random prime detects the full rational rank. The prime used to certify a minor is unrelated to the order of the quantum parameter.

The search uses sparse elimination and sometimes restricts original rows and columns. Every minor used to certify a vanishing is lifted back to the full original matrix and checked there by a separate determinant program. The complete aggregate repeats that full-original check. The omitted rows and columns are never asserted to be zero. Resource-limited partial searches are preserved as historical attempts and cannot discharge an obligation. For the difficult final gaps, exact Schur complements and annihilating projections select additional original rows and columns; the projected matrix itself is never used as the proof certificate. The construction is explained in `FLAG_ORIGINAL_MINOR_EXTENSION_METHOD.md`. The final verifier uses fixed witness order and exact integer blocked elimination, with no adaptive pivot search or floating arithmetic.

The representation backend, packed integer assembly, BGG maps, and independent rank verifier have separate audit receipts. The exact BGG caches include all 3,708 maps and 9,234 diamond checks for each label. Integer assembly checks for overflow and aborts rather than silently truncating. The package retains the source hashes, original matrices, basis manifests, and ordered minor coordinates.

## 4. The final support deduction

The exhaustive support computation uses \(K_n=\binom82-\binom n2\), giving (27,25,22,18,13,7,0) at sizes 2 through 8. For every size n≤6 needed in Theorem 3.1, K_n≥n, so all required degrees a+b≤n are covered. Negative candidates are retained during the recursion, and no artificial bound r≤dim Y or s≤dim Y is imposed.

After the thirteen lower-size inputs and the 68 new vanishings are inserted, the numbers of candidate pairs (degree, highest-weight label), before removal at each stage, are

\[
(42,687,2140,3328,2777,785,1),
\]

and the corresponding numbers after removal are

\[
(42,687,2139,3327,2774,785,1).
\]

At size eight the only remaining pair is degree zero with the zero highest weight. Therefore every constituent of \(E_8^0\), and hence of the principal-block center, is trivial. This proves the claimed equality.

The final support lists 435 possible bidegrees, exactly the nonnegative pairs with r+s≤28. This is a count of possible grading locations, not the dimension of the center and not a claim that every listed cohomology group is nonzero.

## 5. Consequences under the supplied manuscript's identifications

Theorem 1.1 of `Invariant_center_of_type_A_small_quantum_groups.pdf` gives the dimension of the invariant center. Since the entire principal-block center is now invariant at this size,

\[
\dim z_0(\mathfrak{sl}_8)=9^7=4,782,969.
\]

The manuscript's operator-algebra description of the invariant center consequently describes the full principal-block center in this range. Its multiplication is the stated operator-induced product; this conclusion does not identify it with the ordinary multiplication on the diagonal coinvariant ring.

Using Corollary 5.2 of the same manuscript, the reduced isospectral commuting variety is normal for sl8, and for gl8 by the stated affine-plane factor. This is a consequence of the manuscript's comparison and normality criterion. No new Nakajima resolution or general normality theorem is asserted here.

Normality now identifies the reduced isospectral commuting variety with its normalization. Ginzburg proved that this normalization is Cohen–Macaulay and Gorenstein: see [*Isospectral commuting variety, the Harish-Chandra D-module, and principal nilpotent pairs*, Duke Math. J. 161 (2012), 2023–2111](https://arxiv.org/abs/1108.5367). Therefore the reduced isospectral commuting varieties in these certified sizes are also Cohen–Macaulay and Gorenstein. In particular they satisfy Serre's \(S_2\) condition, addressing the earlier depth question. The implication here runs from the certified normality to this stronger structure.

## 6. Reproduction

Extract every part of the proof package into one directory. The Python dependencies are pinned in `requirements_flag_induction.txt`; the accelerated verification also uses a C++17 compiler with OpenMP support. Preserve one unchanged extraction for checking the manifest, and run reproduction in a fresh extraction, since the verifier writes fresh output receipts and the support replay includes a runtime field.

```bash
python verify_sl8_package_manifest.py
python verify_sl8_complete_v10.py --output SL8_RECHECK.json
```

The historical `verify_sl8.py` and older `verify_sl2.py` through `verify_sl7.py` scripts check the operator-side invariant center. The complete G-invariance proof uses `verify_sl8_complete_v10.py`.

The lower-size entry points `verify_sl6_flag_induction.py` and `verify_sl7_flag_induction.py` can be run in their own separate fresh extractions. They regenerate lower certificate files and must not be run in the same extraction immediately before the SL8 check, which authenticates the frozen lower certificates by hash.

The SL8 command runs at most two isolated case workers concurrently. Each worker executes the complete per-case verification, and the parent authenticates its fresh results before the support deduction. The independent fixed-order determinant checker uses at most three OpenMP threads per worker for trailing-row updates; pivot checking and exact arithmetic are unchanged. It freshly checks the 68 original-minor witnesses and all tail dimensions before accepting the support induction. A successful report must have status PASS, both obligation counts equal to 68, empty unresolved/rejected lists, and `SL8_equality_proved` equal to true. Merely reading a saved PASS flag or running the conditional support script is not a substitute for this verification.

`SL8_VERIFIED_RANKS.csv` is the complete machine-readable table below. `WORKING_JOURNAL.md` retains the earlier failed attempts and partial progress as well as the final result. `summarize_sl8_complete_v3.py` regenerates this report only after authenticating the complete aggregate.

## 7. All 68 verified rank equalities

Every row has incoming rank + outgoing rational rank = middle chain dimension. The determinant is that of a specified minor of the original integer incoming differential, reduced modulo the listed prime.

| Family | (r,s) | Incoming rank | Outgoing rank | Middle dimension | Prime | Minor determinant |
|---|---:|---:|---:|---:|---:|---:|
| 2theta | (3,5) | 15 | 0 | 15 | 1009 | 735 |
| 2theta | (3,6) | 63 | 10 | 73 | 1009 | 893 |
| 2theta | (3,7) | 195 | 32 | 227 | 1009 | 591 |
| 2theta | (3,8) | 389 | 61 | 450 | 1009 | 589 |
| 2theta | (3,9) | 575 | 102 | 677 | 1009 | 588 |
| 2theta | (3,10) | 679 | 99 | 778 | 1009 | 287 |
| 2theta | (3,11) | 574 | 78 | 652 | 1009 | 287 |
| 2theta | (3,12) | 392 | 52 | 444 | 1009 | 1005 |
| 2theta | (3,13) | 207 | 25 | 232 | 1009 | 583 |
| 2theta | (4,4) | 25 | 5 | 30 | 1009 | 942 |
| 2theta | (4,5) | 221 | 51 | 272 | 1009 | 676 |
| 2theta | (4,6) | 980 | 232 | 1,212 | 1009 | 871 |
| 2theta | (4,7) | 2,812 | 652 | 3,464 | 1009 | 994 |
| 2theta | (4,8) | 5,720 | 1,394 | 7,114 | 1009 | 85 |
| 2theta | (4,9) | 8,960 | 1,784 | 10,744 | 1009 | 915 |
| 2theta | (4,10) | 9,798 | 1,845 | 11,643 | 1009 | 426 |
| 2theta | (4,11) | 8,454 | 1,504 | 9,958 | 1009 | 1 |
| 2theta | (4,12) | 5,438 | 813 | 6,251 | 1009 | 988 |
| 2theta | (5,5) | 1,630 | 406 | 2,036 | 1009 | 271 |
| 2theta | (5,6) | 6,885 | 1,748 | 8,633 | 1009 | 962 |
| 2theta | (5,7) | 19,718 | 5,262 | 24,980 | 1009 | 664 |
| 2theta | (5,8) | 41,704 | 9,171 | 50,875 | 1009 | 428 |
| 2theta | (5,9) | 59,651 | 12,466 | 72,117 | 1009 | 157 |
| 2theta | (5,10) | 65,822 | 12,853 | 78,675 | 1009 | 552 |
| 2theta | (5,11) | 52,827 | 8,349 | 61,176 | 1009 | 741 |
| 2theta | (6,6) | 29,198 | 8,026 | 37,224 | 1009 | 448 |
| 2theta | (6,7) | 86,522 | 19,832 | 106,354 | 1009 | 160 |
| 2theta | (6,8) | 166,097 | 36,302 | 202,399 | 1009 | 895 |
| 2theta | (6,9) | 238,529 | 48,666 | 287,195 | 1009 | 576 |
| 2theta | (6,10) | 243,443 | 39,702 | 283,145 | 1009 | 707 |
| 2theta | (7,7) | 231,871 | 51,325 | 283,196 | 1009 | 534 |
| 2theta | (7,8) | 445,446 | 92,510 | 537,956 | 1009 | 573 |
| 2theta | (7,9) | 590,527 | 97,701 | 688,228 | 1009 | 200 |
| 2theta | (8,8) | 789,786 | 131,151 | 920,937 | 1009 | 666 |
| mixed | (4,4) | 5 | 0 | 5 | 1009 | 959 |
| mixed | (4,5) | 20 | 0 | 20 | 1009 | 985 |
| mixed | (4,6) | 71 | 2 | 73 | 1009 | 882 |
| mixed | (4,7) | 181 | 8 | 189 | 1009 | 347 |
| mixed | (4,8) | 337 | 19 | 356 | 1009 | 486 |
| mixed | (4,9) | 461 | 26 | 487 | 1009 | 906 |
| mixed | (4,10) | 478 | 25 | 503 | 1009 | 147 |
| mixed | (4,11) | 380 | 21 | 401 | 1009 | 656 |
| mixed | (5,5) | 153 | 7 | 160 | 1009 | 804 |
| mixed | (5,6) | 622 | 50 | 672 | 1009 | 185 |
| mixed | (5,7) | 1,726 | 164 | 1,890 | 1009 | 607 |
| mixed | (5,8) | 3,349 | 296 | 3,645 | 1009 | 494 |
| mixed | (5,9) | 4,618 | 405 | 5,023 | 1009 | 628 |
| mixed | (5,10) | 4,865 | 447 | 5,312 | 1009 | 315 |
| mixed | (6,6) | 2,818 | 303 | 3,121 | 1009 | 374 |
| mixed | (6,7) | 8,131 | 826 | 8,957 | 1009 | 359 |
| mixed | (6,8) | 15,494 | 1,600 | 17,094 | 1009 | 253 |
| mixed | (6,9) | 21,977 | 2,424 | 24,401 | 1009 | 242 |
| mixed | (7,7) | 22,823 | 2,465 | 25,288 | 1009 | 569 |
| mixed | (7,8) | 44,953 | 5,303 | 50,256 | 1009 | 948 |
| theta_plus_2omega3 | (4,6) | 14 | 1 | 15 | 1009 | 508 |
| theta_plus_2omega3 | (4,7) | 52 | 3 | 55 | 1009 | 659 |
| theta_plus_2omega3 | (4,8) | 99 | 3 | 102 | 1009 | 662 |
| theta_plus_2omega3 | (4,9) | 113 | 3 | 116 | 1009 | 353 |
| theta_plus_2omega3 | (4,10) | 98 | 2 | 100 | 1009 | 109 |
| theta_plus_2omega3 | (5,5) | 43 | 2 | 45 | 1009 | 676 |
| theta_plus_2omega3 | (5,6) | 225 | 15 | 240 | 1009 | 884 |
| theta_plus_2omega3 | (5,7) | 631 | 34 | 665 | 1009 | 813 |
| theta_plus_2omega3 | (5,8) | 1,072 | 63 | 1,135 | 1009 | 603 |
| theta_plus_2omega3 | (5,9) | 1,345 | 71 | 1,416 | 1009 | 454 |
| theta_plus_2omega3 | (6,6) | 1,084 | 69 | 1,153 | 1009 | 974 |
| theta_plus_2omega3 | (6,7) | 2,826 | 194 | 3,020 | 1009 | 20 |
| theta_plus_2omega3 | (6,8) | 5,052 | 348 | 5,400 | 1009 | 804 |
| theta_plus_2omega3 | (7,7) | 7,654 | 560 | 8,214 | 1009 | 202 |
