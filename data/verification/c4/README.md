# C₄ principal block

The Atlas gives **90 of 153 cell dimensions**. Columns 1 and 2 are complete. In column 3 the calculation determines the multiplicity of the 42-dimensional representation in every row and the full decomposition in rows 12 through 16. Of the 90 known totals, 33 are on the Hodge edges and 57 are interior.

The 27-dimensional little adjoint is the primitive exterior square of the defining representation of Sp₈. The 42-dimensional representation is the primitive fourth exterior power of that defining representation. In simple-root coordinates the two highest weights are (1,2,2,1) and (1,2,3,2). We use αᵢ = eᵢ − eᵢ₊₁ for i < 4 and α₄ = 2e₄.

## Exact decompositions

Each entry in the first two columns is a sum of the trivial representation, L(ω₂) and L(ω₄). The table gives their multiplicities in that order. The first row of the Atlas is numbered 0.

| Row | Column 1 | Dimension | Column 2 | Dimension |
|---:|---:|---:|---:|---:|
| 1 | 1, 0, 0 | 1 | — | — |
| 2 | 4, 0, 0 | 4 | 1, 0, 0 | 1 |
| 3 | 10, 0, 0 | 10 | 4, 0, 0 | 4 |
| 4 | 20, 0, 0 | 20 | 10, 0, 0 | 10 |
| 5 | 34, 0, 0 | 34 | 20, 0, 0 | 20 |
| 6 | 52, 0, 0 | 52 | 35, 0, 0 | 35 |
| 7 | 73, 3, 0 | 154 | 56, 0, 0 | 56 |
| 8 | 92, 8, 0 | 308 | 82, 3, 0 | 163 |
| 9 | 103, 11, 0 | 400 | 108, 8, 0 | 324 |
| 10 | 104, 12, 0 | 428 | 128, 14, 2 | 590 |
| 11 | 94, 9, 0 | 337 | 136, 20, 8 | 1012 |
| 12 | 76, 4, 0 | 184 | 127, 18, 9 | 991 |
| 13 | 54, 1, 0 | 81 | 100, 8, 4 | 484 |
| 14 | 32, 0, 0 | 32 | 64, 1, 1 | 133 |
| 15 | 15, 0, 0 | 15 | 32, 0, 0 | 32 |
| 16 | 4, 0, 0 | 4 | 9, 0, 0 | 9 |

In column 1 the multiplicities of L(ω₂) in rows 7–13 are 3, 8, 11, 12, 9, 4, 1. This reverses the vector multiplicities in the corresponding [B₄ computation](../b4/README.md). The invariant multiplicities agree row by row in columns 1 and 2. Both comparisons are observations from separate calculations.

In column 3 the 42-dimensional representation has multiplicities 11, 24, 17, 4 in rows 11–14 and zero elsewhere. The decompositions at the bottom of the column are as follows.

| Row | Trivial | L(ω₂) | L(ω₄) | Dimension |
|---:|---:|---:|---:|---:|
| 12 | 152 | 28 | 24 | 1916 |
| 13 | 140 | 24 | 17 | 1502 |
| 14 | 100 | 8 | 4 | 484 |
| 15 | 54 | 1 | 0 | 81 |
| 16 | 16 | 0 | 0 | 16 |

The 90 known dimensions sum to **17,719**. Those cells contain 4,402 trivial summands, 319 copies of L(ω₂) and 112 copies of L(ω₄). Across all cells the respective lower bounds are 6,510, 408 and 145. Thus the center has dimension at least **6,510 + 408 × 27 + 145 × 42 = 23,616**. Other representations and higher multiplicities remain possible in the open cells.

## Reproduce the results

Use Python 3.10 or later with assertions enabled from the repository root. The C₄ calculation uses the standard library.

```sh
# Test the symplectic coefficient action.
python tools/c4_coefficients.py
# Rebuild the two differentials for every candidate at (13,3).
python tools/c4_bgg.py 13 3
# Recompute all 108 listed complexes, the bounds and the partial record.
python tools/verify_c4.py
```

The [rank file](differential-ranks.json) records the three adjacent chain dimensions, the two ranks and the resulting multiplicity for every selected weight. Scope `full` includes every dominant weight whose middle term is nonzero. Scope `omega4` selects only L(ω₄) in column 3, rows 3–11. An omitted weight in that scope is not assigned a rank. The [replay](../../../tools/c4_bgg.py) rebuilds both integral matrices, checks that their composition vanishes and computes ranks over the rationals. Publication validation runs the [full verifier](../../../tools/verify_c4.py).

The [certificate](certified-computation.json) separates the independent character calculation (`bgg_chain_bounds`) from the intervals after inserting ranks and applying Lefschetz (`propagated_multiplicity_bounds`). A null upper endpoint supplies no upper bound. The field `exact_interior_cells` lists full interior decompositions. The [catalog](../../centers.json) uses null for open cell totals. Its representation list counts only the 90 known cells.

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

Finally, at fixed i, multiplicities increase weakly toward j = 16. The verifier takes the largest applicable lower bound separately for each position and weight, then sums once per position. These bounds use neither an assumed invariant dimension nor a graded comparison with an isospectral fiber.
