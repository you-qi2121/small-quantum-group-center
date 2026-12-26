# C₄ principal block

**All 153 cell totals are exact under the stated comparisons.** The center has dimension **24,624** and its invariant subspace has dimension **6,561**. The 42 cells with nontrivial action are marked on the [Type C page](https://you-qi2121.github.io/small-quantum-group-center/type-c.html#c4-principal).

| Representation of Sp₈ | Dimension | Multiplicity | Contribution |
|---|---:|---:|---:|
| [Trivial](cartan.md) | 1 | 6,561 | 6,561 |
| [L(ω₂)](omega2.md) | 27 | 417 | 11,259 |
| [L(ω₄)](omega4.md) | 42 | 162 | 6,804 |

The [multiplicity tables](cartan-multiplicities.json) determine each of these three summands in every position. To prove completeness we exclude all other possible summands. The [adjoint](adjoint.md), [L(ω₁+ω₃)](c4_315.md) and [L(2ω₂)](c4_308.md) vanish in all degrees. The [diagonal and Weyl sign arguments](sign.md) and [remaining BGG checks](midpoints.md) close the last 25 entries, which contribute 266 trivial summands.

The 27-dimensional little adjoint is the primitive exterior square of the defining representation of Sp₈. The 42-dimensional representation is the primitive fourth exterior power of that defining representation. In simple-root coordinates the two highest weights are (1,2,2,1) and (1,2,3,2). We use αᵢ = eᵢ − eᵢ₊₁ for i < 4 and α₄ = 2e₄.

## Exact decompositions

Each entry below lists the multiplicities of the trivial representation, L(ω₂) and L(ω₄), in that order. Row and column numbering starts at 0. A dash denotes a position outside the table.

| Row | Column 1 | Column 2 | Column 3 | Dimension in column 3 |
|---:|---:|---:|---:|---:|
| 1 | 1, 0, 0 | — | — | — |
| 2 | 4, 0, 0 | 1, 0, 0 | — | — |
| 3 | 10, 0, 0 | 4, 0, 0 | 1, 0, 0 | 1 |
| 4 | 20, 0, 0 | 10, 0, 0 | 4, 0, 0 | 4 |
| 5 | 34, 0, 0 | 20, 0, 0 | 10, 0, 0 | 10 |
| 6 | 52, 0, 0 | 35, 0, 0 | 20, 0, 0 | 20 |
| 7 | 73, 3, 0 | 56, 0, 0 | 35, 0, 0 | 35 |
| 8 | 92, 8, 0 | 82, 3, 0 | 56, 0, 0 | 56 |
| 9 | 103, 11, 0 | 108, 8, 0 | 83, 3, 0 | 164 |
| 10 | 104, 12, 0 | 128, 14, 2 | 112, 8, 0 | 328 |
| 11 | 94, 9, 0 | 136, 20, 8 | 137, 16, 11 | 1031 |
| 12 | 76, 4, 0 | 127, 18, 9 | 152, 28, 24 | 1916 |
| 13 | 54, 1, 0 | 100, 8, 4 | 140, 24, 17 | 1502 |
| 14 | 32, 0, 0 | 64, 1, 1 | 100, 8, 4 | 484 |
| 15 | 15, 0, 0 | 32, 0, 0 | 54, 1, 0 | 81 |
| 16 | 4, 0, 0 | 9, 0, 0 | 16, 0, 0 | 16 |

Here are columns 4 and 5 through the Lefschetz midpoint.

| Cell | Trivial | L(ω₂) | L(ω₄) | Dimension |
|---|---:|---:|---:|---:|
| (4,4) | 1 | 0 | 0 | 1 |
| (5,4) | 4 | 0 | 0 | 4 |
| (6,4) | 10 | 0 | 0 | 10 |
| (7,4) | 20 | 0 | 0 | 20 |
| (8,4) | 35 | 0 | 0 | 35 |
| (9,4) | 56 | 0 | 0 | 56 |
| (10,4) | 83 | 3 | 0 | 164 |
| (11,4) | 112 | 8 | 4 | 496 |
| (12,4) | 140 | 19 | 19 | 1,451 |
| (5,5) | 1 | 0 | 0 | 1 |
| (6,5) | 4 | 0 | 0 | 4 |
| (7,5) | 10 | 0 | 0 | 10 |
| (8,5) | 20 | 0 | 0 | 20 |
| (9,5) | 35 | 0 | 0 | 35 |
| (10,5) | 56 | 0 | 0 | 56 |
| (11,5) | 83 | 3 | 1 | 206 |

At (11,5) the degree-six BGG terms for the two fundamental representations have dimensions 41,197 and 14,484. The adjacent ranks give 41,197 − 9,034 − 32,160 = 3 and 14,484 − 2,967 − 11,516 = 1. These agree with the independent Cartan calculation. The inclusion from (10,4) to (11,5) therefore adds exactly one copy of L(ω₄).

## Comparison with B₄

The invariant multiplicities agree at all 111 positions common to this calculation and the [B₄ table](../b4/README.md) with 111 exact cells. In column 1, rows 7–13, the C₄ multiplicities of L(ω₂) are 3, 8, 11, 12, 9, 4, 1. This reverses the B₄ vector multiplicities. Already in column 2, reading B₄ rows 8–14 and C₄ rows 14–8 gives different sequences.

| B₄ row | 8 | 9 | 10 | 11 | 12 | 13 | 14 |
|---|---:|---:|---:|---:|---:|---:|---:|
| B₄ vector | 1 | 8 | 22 | 32 | 32 | 20 | 5 |
| C₄ little adjoint, reversed | 1 | 8 | 18 | 20 | 14 | 8 | 3 |

At (11,4) the invariant multiplicity is 112 in both types. B₄ has twelve vector summands, whereas C₄ has eight copies of L(ω₂) and four of L(ω₄). At (12,4) the invariant multiplicity is 140 in both types and the corresponding nontrivial copy counts are 34 and 19 + 19. Thus even summing the nontrivial multiplicities does not give equality in general. B₄ already contains 26 adjoint copies in its computed cells. The [C₄ adjoint calculation](adjoint.md) excludes the adjoint everywhere. The C₄ verifier uses no B₄ results.

## Reproduce the results

Run from the repository root with Python 3.10 or later and assertions enabled. The standard library suffices for the rational calculation. The [accelerated replay](midpoints.md) uses the .NET SDK (8 or later) or the Windows .NET Framework compiler.

```sh
# Check the coefficient action and the direct BGG ranks in one cell.
python tools/c4_coefficients.py
python tools/c4_bgg.py 11 5
# Prove adjoint vanishing in all degrees.
python tools/c4_adjoint.py
# Check the two all-degree wall calculations and the degree-15 sign test.
python tools/c4_315.py
python tools/c4_308.py
python tools/c4_sign.py
# Check a midpoint with every remaining candidate.
python tools/c4_bgg.py 9 7
# Compute the three individual Cartan multiplicities at (11,5).
python tools/c4_cartan.py 11 5
python tools/c4_omega2.py 11 5
python tools/c4_omega4.py 11 5
# Recompute the bounds on generators, all tables and 354 BGG weight complexes.
python tools/verify_c4.py
```

The [BGG rank file](differential-ranks.json) records the adjacent dimensions and ranks and the resulting multiplicity, indexed by position and highest weight. Two candidates at (11,4) and (12,4) have the same dimension 594 and distinct weights. Scope `full` includes all weights with a nonzero middle term. Scope `nontrivial` includes every such nontrivial weight. This applies in column 3, rows 5–10, and at (11,4), (12,4) and (11,5). Scope `residual` applies at (4,4) through (10,4) and at (10,5). It checks every candidate outside the four representations treated by the Cartan and adjoint calculations. The [direct replay](../../../tools/c4_bgg.py) checks integral composition and rational ranks for these first 294 weight complexes. For the final 60 complexes the scopes `midpoint` and `sign` and the rank bounds are explained in [the last four BGG calculations](midpoints.md). The construction of the differentials is independent of the graded comparison.

For 92 residual complexes checked in columns 4 and 5, including the remaining weights at (11,5), a separate calculation modulo 65,521 attains the outgoing rank upper bound given by negative Hochschild vanishing. A nonzero minor modulo that prime is nonzero in characteristic zero. This proves zero multiplicity in each of these complexes. The repository replay computes the ranks directly over the rationals.

The [full verifier](../../../tools/verify_c4.py) evaluates all 81 invariant cells up to reflection. For each fundamental representation it verifies a generation bound and calculates through total degree eleven, including vanishing throughout degree eleven. The bounds then force vanishing in all higher degrees. See the [second fundamental](omega2.md) and [fourth fundamental](omega4.md) calculations for the wall equations, lifting arguments and degree checks. Every overlap with the BGG calculation is tested.

The [certificate](certified-computation.json) retains the independent character bounds in `bgg_chain_bounds`. The field `propagated_multiplicity_bounds` includes the direct ranks and the Cartan tables. The field `exact_interior_cells` lists all 120 interior decompositions. The [catalog](../../centers.json) counts every cell. The lower bounds retained for compatibility are now attained.

## Computation and hypotheses

Use X = Sp₈/B, Y = T*X and N = dim X = 16. Row r and column c mean i = r − c, j = r + c and dilation weight −2r. The calculation uses the principal-block comparison of [Bezrukavnikov–Lachowska](https://arxiv.org/abs/math/0609819) and the BGG description and equivariant symplectic Lefschetz action in [Hemelsoet–Voorhaar](https://arxiv.org/abs/2104.05113), Theorems 2.5–2.6 and Corollary 2.18. The graded calculation uses the [principal comparison](cartan.md) and, for the line r − c = 1, the [minimal parabolic comparison](sign.md). For the quantum interpretation assume odd root order ℓ > 8 and the standard localization and Hochschild comparison hypotheses.

At c = 0 the Hodge entries are the coefficients of the Weyl length polynomial with exponents 1,3,5,7. Their representations are trivial. Reflection sends (r,c) to (16−c,16−r), giving the other edge. The two edges meet once.

For the BGG calculation let u have the 16 positive-root weights and n the negatives. Use the following identity of Cartan characters.

```text
V = sum over 0 ≤ h ≤ c of Sym^(c−h)(u) ⊗ ∧^h(u) ⊗ ∧^(j−h)(n).
```

For dominant λ the degree-k term has dimension dₖ given by summing the multiplicities of w(λ+ρ)−ρ in V over Weyl elements of length k, with ρ = (4,3,2,1). In this fixed summand the Hochschild degree is k+j−2r = k−i. Negative Hochschild vanishing gives exactness in every degree below i. Starting with rank −1 equal to zero, the rank leaving degree k < i equals dₖ minus the incoming rank. If uᵢ denotes dᵢ minus the incoming rank at i, the multiplicity lies between max(0,uᵢ−dᵢ₊₁) and uᵢ.

For the selected weights the exact cohomology multiplicity is dᵢ minus both adjacent ranks. For instance, at (13,3) the three chain dimensions and the ranks are

| Dimension of irreducible | Chain dimensions | Incoming rank | Outgoing rank | Multiplicity |
|---:|---:|---:|---:|---:|
| 1 | 1532, 3648, 3933 | 1271 | 2237 | 140 |
| 27 | 35, 152, 150 | 35 | 93 | 24 |
| 42 | 17, 43, 26 | 15 | 11 | 17 |
| 36 | 3, 26, 63 | 3 | 23 | 0 |
| 315 | 0, 2, 11 | 0 | 2 | 0 |

The [symplectic basis](../../../tools/c4_coefficients.py) uses $E_{ij}-E_{4+j,4+i}$, $E_{i,4+j}+E_{j,4+i}$ and $E_{i,4+i}$ for positive roots, and the transposes for negative roots. The [coefficient action](../../../tools/orthogonal_coefficients.py) uses the dual action on symmetric coordinates and includes the vertical correction when a horizontal factor brackets into the Borel. The character formula above describes the weights of this action.

The [BGG construction](../../../tools/rank_four_bgg.py) uses signed Bruhat covers and exact right division in a PBW basis. For the larger rational complexes the [C₄ filtration](../../../tools/c4_filtered.py) uses the coefficient of the cominuscule root α₄. The grade is the triple consisting of its negative coefficient in the weight, the number of horizontal factors containing α₄ and the number of symmetric factors containing α₄. The [shared elimination algorithm](../b4/higher-bgg.md) checks the filtration entry by entry and retains the off-diagonal equations in the rank calculation. The incoming ranks must also agree with the independent negative-degree computation.

At fixed i, multiplicities increase weakly toward j = 16. The verifier checks this for each Cartan table and checks the independent lower and upper bounds from the BGG calculation before including the exact multiplicities. A full total requires exhaustive screening of the other possible weights.
