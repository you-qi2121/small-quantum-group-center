# Independent finite support audit of the flag induction

Date: 2026-12-13.

**Result.** A new standalone implementation reproduces the six reported
M=7 counts exactly, validates the complete finite exclusion list through
rank five, and reproduces the three rank-six positive-Hochschild-degree
obstructions and the three possible nontrivial center labels at M=8.
A separate M=6 run uses only the two rank-four BGG inputs and still leaves
only the trivial center label.

The combinatorial implementation treats its BGG removals as explicit
inputs. It computes no differential ranks. The project separately
discharges those inputs with the exact modular-minor certificates linked
by `certify_flag_induction.py`. Thus its use of the word “conditional”
identifies the interface between support and rank calculations, not an
additional unverified input to that combined certificate.

The source being audited is Sections 2–4 of
`type_A_flag_induction_source.txt`. The present files neither import nor
copy an implementation accompanying that note.

## 1. Exact state and the two Pieri operations

The state at size m is a finite set of quadruples

\[
(k,\lambda,r,s),\qquad \lambda_1\ge\cdots\ge\lambda_m,
\quad\sum_i\lambda_i=0.
\]

It is stored as a dictionary from `(k,lambda)` to the complete set of
`(r,s)` pairs. The initial state is `(0,(0),0,0)` at size one. Every later
state is a support upper bound; multiplicities are not inferred.

For a parent weight nu of length m-1, the program first adds a horizontal
strip of size c. This is implemented directly by the interlacing conditions

\[
\mu_1\ge\nu_1\ge\mu_2\ge\nu_2\ge\cdots
\ge\mu_{m-1}\ge\nu_{m-1},
\qquad\sum_i(\mu_i-\nu_i)=c.
\]

It then adds vertical strips of sizes A and B, each by adding one to A or
B distinct rows and retaining dominance. These rules apply unchanged to
negative coordinates, so no artificial polynomial-weight restriction or
determinant-twist cutoff is imposed.

The code independently checks 68 multiplicity-free Pieri dimension
identities in ranks one through four, including weights with negative
coordinates. The checks use the Weyl dimension formula and the dimensions
of symmetric and exterior powers. These verify the direction and bounds
of the strip rules, rather than merely repeating their combinatorics.

## 2. BWB and bidegree tracking

For d=A+B+c, the program sorts

\[
(-d,\mu)+(m-1,m-2,\ldots,0).
\]

Repeated entries are discarded. Every nonsingular result is independently
compared with the insertion formula in Lemma 2.1, including its crossing
number i. The state update is

\[
r=r'+A+c,\qquad s=s'+B+c,\qquad
k=k'+A+B+2c-i.
\]

For each fixed `(k,r,s)`, the generated label set is intersected with its
image under `lambda -> (-lambda_m,...,-lambda_1)`. This is an intersection
of bidegree sets, not merely of lists of labels. Exchange of r and s is
verified as an invariant of every stage. It is not used to discard
additional states during propagation.

## 3. Finite bounds, negative k, and why r or s is not capped at N_m

For target size M, put

\[
K_m=\binom M2-\binom m2.
\]

The update gives `k' <= k+m-1`. Hence every parent of a child with
`k <= K_m` has `k' <= K_(m-1)`. Induction proves that these cutoffs lose
no possible degree-zero constituent at M. The enumeration bound is

\[
A+B+2c\le K_m-k'+m-1,
\]

with `0 <= A,B <= m-1`; it follows from the child cutoff and `i <= m-1`.
The implementation groups entries with the same parent weight, uses the
largest required budget in the group, and applies the exact child cutoff
to each parent degree separately.

There is no lower cutoff on k in the algorithm. Negative k is retained,
as in the source note. Nevertheless the enumeration is finite. Writing
`q=r+s-k`, the update gives

\[
q=q'+i.
\]

Starting at q=0, every generated state has `0 <= q <= N_m`, even if it
is a false support candidate or has negative k. Consequently

\[
k\ge-N_m,\qquad r+s\le N_m+K_m=N_M.
\]

The code checks these consequences; it does not impose the incorrect
individual bounds `r <= N_m` or `s <= N_m`. For example, the M=7 run at
size two contains `(k,lambda,r,s)=(2,(1,-1),2,1)`, although `N_2=1`,
and its largest r at size two is eleven.

For every n needed by Theorem 3.1, namely `2 <= n <= M-2`, the cutoff
`K_n` is at least n. Thus the stored support covers every degree
`k=a+b <= n` appearing in the theorem. It is not only an approximation
to a smaller, insufficient positive-degree window.

## 4. Exactly which BGG inputs are used

The conditional run deletes only the label `k=2, lambda=2theta` in the
following bidegrees and their exchanges:

| Size | Bidegrees with r <= s |
|---:|---|
| 4 | (3,3), (3,4) |
| 5 | (3,4), (3,5), (3,6), (3,7), (3,8), (4,4), (4,5), (4,6), (4,7), (5,5), (5,6) |

These are precisely the candidates satisfying both inequalities of
Theorem 3.1 through size five. There are no such candidates at sizes two
or three, and no additional qualifying degree or label at sizes four or
five. Both M=7 and M=8 runs independently give the same list. There are
three ordered bidegrees at size four and twenty at size five.

The removal function takes the intersection with this explicit list. It
does not delete all occurrences of a label unconditionally: any unlisted
bidegree would remain and would be reported. No unlisted bidegrees occur.

There are thirteen distinct BGG multiplicity calculations up to exchange.
The smaller checks JSON lists each with its F-cohomological degree
`d=r+s-2` and its Serre-dual geometric module parameters. The standalone
support calculation does not claim those ranks itself.

## 5. Pair counts and controls

The counts below are numbers of `(k,lambda)` pairs after the duality
intersection and before the BGG removal at that size.

| Target M | Deletions used | Sizes | Pair counts |
|---:|---|---|---|
| 7 | None | 2,3,4,5,6,7 | 31,329,710,710,276,5 |
| 7 | Listed size-four and size-five rows | 2,3,4,5,6,7 | **31,329,710,698,260,1** |
| 8 | None | 2,3,4,5,6,7,8 | 42,687,2140,3362,2867,890,11 |
| 8 | Listed size-four and size-five rows | 2,3,4,5,6,7,8 | **42,687,2140,3328,2777,797,4** |

In the M=7 conditional run the size-four removal changes 710 pairs to
709; the size-five removal changes 698 to 697. The final state is exactly
`k=0,lambda=0`, supported in 253 bidegrees. Its center labels at size six
are also trivial.

Retaining negative k is observable in the no-removal M=8 control. Its
final state includes the false candidate

\[
k=-1,\qquad\lambda=(1,1,0,0,0,0,-1,-1),
\]

in ten ordered bidegrees. Up to exchange these are `(4,4),(4,5),(4,6),
(4,7),(5,5),(5,6)`. This pair is retained in the output. All other completed
runs have no negative-k pair after their duality intersections. Thus the
reported counts have not been obtained by silently invoking negative-HH
vanishing as an extra pruning rule.

## 6. SL6 needs only the two size-four checks

The separate wrapper `flag_induction_sl6_rank4_only_v1.py` runs the same
engine with M=6 and permits removal only at size four. Its before-removal
pair counts are

\[
22,139,186,86,1\qquad(m=2,3,4,5,6).
\]

The final state is only `k=0,lambda=0`, in 136 bidegrees. At size five,
`k=2,lambda=2theta` is explicitly retained in all twenty ordered
bidegrees. Therefore no size-five BGG computation is needed for this SL6
argument. This also agrees with Theorem 3.1, whose M=6 hypotheses stop at
size four.

The two external rank checks are the maps with matrix shapes 3 by 6 and
4 by 26 in the source note. Their surjectivity supplies the entire BGG
input to the SL6 induction. The M=7/M=8 support files are not modified by
this separate wrapper.

## 7. Exact remaining rank-six obligations for SL8

After the size-four and size-five removals, the only size-six candidates
meeting the two-sided exclusion are in k=2:

| Highest weight | Dynkin labels | Ordered bidegrees | Cases up to r/s exchange |
|---|---|---:|---:|
| (2,0,0,0,0,-2) | (2,0,0,0,2) | 63 | 34 |
| (2,1,0,0,-1,-2) | (1,1,0,1,1) | 36 | 20 |
| (2,1,1,-1,-1,-2) | (1,0,2,0,1) | 25 | 14 |

All three weights are self-dual. The complete list of the 68 cases can be
given compactly as follows; each interval includes every integer endpoint.

| Highest weight | r | Allowed s, with r <= s |
|---|---:|---|
| (2,0,0,0,0,-2) | 3 | 5 through 13 |
| | 4 | 4 through 12 |
| | 5 | 5 through 11 |
| | 6 | 6 through 10 |
| | 7 | 7 through 9 |
| | 8 | 8 |
| (2,1,0,0,-1,-2) | 4 | 4 through 11 |
| | 5 | 5 through 10 |
| | 6 | 6 through 9 |
| | 7 | 7 through 8 |
| (2,1,1,-1,-1,-2) | 4 | 6 through 10 |
| | 5 | 5 through 9 |
| | 6 | 6 through 8 |
| | 7 | 7 |

These are 68 type/bidegree calculations across 34 distinct unordered
bidegrees. The maximum individual index is thirteen and the maximum
sum r+s is sixteen. Their F-cohomology degree is `r+s-2`. With `N_6=15`,
the equivalent geometric parameters are

\[
a=15-r,\quad b=s,\quad
q=17-r-s,\quad j=15-r+s,\quad
\text{fiber weight}=-2(15-r).
\]

All of these indices are supplied per row in
`flag_induction_support_v1_checks.json`. No rank-six deletion, cohomology
vanishing, or BGG rank is asserted by this output. In particular the
condition on the entire torus weight space `(E_6^2)_(2theta)` cannot be
replaced by checking only the irreducible label `2theta`: the other two
labels must also be excluded wherever they appear.

The direct M=8 iteration, with only the already listed size-four/size-five
inputs, leaves zero and precisely

\[
\omega_2+\omega_6,\qquad\omega_3+\omega_5,\qquad2\omega_4
\]

as degree-zero labels. Their ordered bidegree-support sizes are 63, 55,
and 63 respectively; the zero label has 435. These are upper-bound
candidates, not asserted occurrences or counterexamples.

## 8. Files and reproduction

- `flag_induction_support_v1.py`: standalone standard-library engine,
  including Pieri dimension controls and independent BWB sorting.
- `flag_induction_support_v1.json`: all intermediate support sets for
  both target sizes, with and without the two rank-specific removals.
- `flag_induction_support_v1_checks.json`: the thirteen input checks and
  sixty-eight rank-six future cases, with exact bidegrees and translations.
- `flag_induction_sl6_rank4_only_v1.py` and its JSON: the separate M=6
  calculation retaining all size-five positive-HH candidates.
- The corresponding run logs record stage timings and counts.

Run:

```bash
python3 flag_induction_support_v1.py
python3 flag_induction_sl6_rank4_only_v1.py
```

The full-support JSON is compactly serialized without removing any state;
it occupies about 8.2 MB. The final four-run calculation used approximately
137 MiB peak RSS. No matrix construction or project-code import occurs in
the standalone engine. The separate M=6 wrapper imports that engine.

Frozen main-source SHA-256:

```text
b377bd6d0e24a0f1c691a62e39130830a3c986d48ead8ab50b6c216cf417d2b3
```

Main support JSON SHA-256:

```text
11686ec8221d87127d5f6919409f5b0a8b817204c0c31ae13d3fd9d1a8ff3bec
```

Finite-checks JSON SHA-256:

```text
43958c349f80d712fe59c7022ec7264f7394a079cc3d7195fdf670781c5916e3
```

M=6 rank-four-only JSON SHA-256:

```text
27d59d2374e91f460115a47a7aff103ed87d8a749700a62f51838bc3244e5635
```
