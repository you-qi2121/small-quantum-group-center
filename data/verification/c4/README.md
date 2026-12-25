# C₄ principal block

**111 of 153 cell totals are exact.** This includes the Hodge edges, columns 1–3, positions (11,4) and (12,4), and their Lefschetz reflections. We also compute three multiplicities in **every** cell under the [graded Cartan comparison](cartan.md).

| Representation of Sp₈ | Dimension | Copies in the 111 exact cells | Copies across all 153 cells |
|---|---:|---:|---:|
| [Trivial](cartan.md) | 1 | 5,682 | 6,561 |
| [L(ω₂)](omega2.md) | 27 | 408 | 417 |
| [L(ω₄)](omega4.md) | 42 | 161 | 162 |

The 111 known dimensions sum to **23,460**. The three complete [multiplicity tables](cartan-multiplicities.json) give a lower bound of **6,561 + 417 × 27 + 162 × 42 = 24,624** on the full dimension. Other highest weights remain possible in the 42 unresolved cells. For instance, (11,5) contains 83 trivial summands, three copies of L(ω₂) and one copy of L(ω₄), so its dimension is at least 206. Its total stays open.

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

In column 4, the two additional calculations through the midpoint give

| Cell | Trivial | L(ω₂) | L(ω₄) | Dimension |
|---|---:|---:|---:|---:|
| (11,4) | 112 | 8 | 4 | 496 |
| (12,4) | 140 | 19 | 19 | 1,451 |

At all 111 common exact positions the invariant multiplicities agree with those in the [B₄ computation](../b4/README.md). In column 1, rows 7–13, the multiplicities of L(ω₂) are 3, 8, 11, 12, 9, 4, 1. This reverses the B₄ vector multiplicities. The C₄ verifier reads no B₄ results.

## Reproduce the results

Use Python 3.10 or later with assertions enabled from the repository root. The C₄ calculation uses the standard library.

```sh
# Check the coefficient action and the direct BGG ranks in one cell.
python tools/c4_coefficients.py
python tools/c4_bgg.py 13 3
# Compute the three individual Cartan multiplicities at (11,5).
python tools/c4_cartan.py 11 5
python tools/c4_omega2.py 11 5
python tools/c4_omega4.py 11 5
# Recompute the bounds on generators, all tables and 199 BGG weight complexes.
python tools/verify_c4.py
```

The [BGG rank file](differential-ranks.json) records the adjacent dimensions and ranks and the resulting multiplicity, indexed by position and highest weight. Two candidates at (11,4) and (12,4) have the same dimension 594 and distinct weights. Scope `full` includes all weights with a nonzero middle term. Scope `nontrivial` includes every such nontrivial weight. The latter applies in column 3, rows 5–10, and at (11,4) and (12,4). Here the trivial multiplicity is supplied by the Cartan calculation. The [direct replay](../../../tools/c4_bgg.py) constructs both integral matrices, checks that their composition vanishes and computes ranks over the rationals. It is independent of the graded comparison.

The [full verifier](../../../tools/verify_c4.py) evaluates all 81 invariant cells up to reflection. For each fundamental representation it verifies a generation bound and calculates through total degree eleven, including vanishing throughout degree eleven. The bounds then force vanishing in all higher degrees. See the [second fundamental](omega2.md) and [fourth fundamental](omega4.md) calculations for the wall equations, lifting arguments and degree checks. Every overlap with the BGG calculation is tested.

The [certificate](certified-computation.json) retains the independent character bounds in `bgg_chain_bounds`. The field `propagated_multiplicity_bounds` includes the direct ranks and the Cartan tables. A missing weight in an unscreened cell is unknown. The field `exact_interior_cells` lists the 78 complete interior decompositions. The [catalog](../../centers.json) uses null for a missing total and counts only exact cells in the representation list. Its invariant dimension covers the full table.

## Computation and hypotheses

Use X = Sp₈/B, Y = T*X and N = dim X = 16. Row r and column c mean i = r − c, j = r + c and dilation weight −2r. The calculation uses the principal-block comparison of [Bezrukavnikov–Lachowska](https://arxiv.org/abs/math/0609819) and the BGG description and equivariant symplectic Lefschetz action in [Hemelsoet–Voorhaar](https://arxiv.org/abs/2104.05113), Theorems 2.5–2.6 and Corollary 2.18. For the quantum interpretation assume odd root order ℓ > 8 and the standard localization and Hochschild comparison hypotheses.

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

The [BGG construction](../../../tools/rank_four_bgg.py) uses signed Bruhat covers and exact right division in a PBW basis. For the larger complexes the [C₄ filtration](../../../tools/c4_filtered.py) uses the coefficient of the cominuscule root α₄. The grade is the triple consisting of its negative coefficient in the weight, the number of horizontal factors containing α₄ and the number of symmetric factors containing α₄. The [shared elimination algorithm](../b4/higher-bgg.md) checks the filtration entry by entry and retains the off-diagonal equations in the rank calculation. The incoming ranks must also agree with the independent negative-degree computation.

At fixed i, multiplicities increase weakly toward j = 16. The verifier checks this for each Cartan table and checks the independent lower and upper bounds from the BGG calculation before including the exact multiplicities. A full total requires exhaustive screening of the other possible weights.
