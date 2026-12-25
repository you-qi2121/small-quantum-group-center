# C₄ principal block

The calculation gives 33 exact cell totals out of 153 and proves that the action is nontrivial. It determines the **entire nontrivial part** in three interior cells, leaving the invariant multiplicity in each of those cells open.

| Atlas row and column | Sheaf degrees (i,j) | Copies of L(ω₂) | Copies of L(ω₄) | Nontrivial dimension |
|---|---|---:|---:|---:|
| (13,1) | (12,14) | 1 | 0 | 27 |
| (14,2) | (12,16) | 1 | 1 | 69 |
| (15,3) | (12,18) | 1 | 0 | 27 |

The 27-dimensional little adjoint is the primitive exterior square of the defining representation of Sp₈. The 42-dimensional representation is the primitive fourth exterior power of that defining representation. In simple-root coordinates the two highest weights are (1,2,2,1) and (1,2,3,2). We use αᵢ = eᵢ − eᵢ₊₁ for i < 4 and α₄ = 2e₄.

Across the principal block there are at least 3,460 trivial summands, 64 copies of L(ω₂) and 22 copies of L(ω₄). Thus the total dimension is at least **3,460 + 64 × 27 + 22 × 42 = 6,112**. Other constituents and further copies remain possible.

## Reproduce the results

Run `python tools/verify_c4.py` from the repository root using Python 3.10 or later with assertions enabled. The [standard-library verifier](../../../tools/verify_c4.py) recomputes the [certificate](certified-computation.json) and compares the partial [catalog](../../centers.json) record. Publication validation runs the same check. It needs no type B data.

- The field `table` contains exact dimensions. A null entry denotes an open total. The 33 Hodge edge entries sum to 767, the subtotal used for the representation list.
- The field `exact_nontrivial_cells` records the three complete nonzero nontrivial parts displayed above. All other nontrivial weights vanish in those three cells.
- The field `bgg_chain_bounds` records chain dimensions through degree i+1, incoming ranks, and bounds for 39 positions in columns 1–3 with row + column at most 16. The verifier screens every regular weight and independently enumerates all 384 dot-orbit elements for the trivial representation and the two indicated fundamental representations.
- The field `propagated_multiplicity_bounds` gives intervals after reflection and Lefschetz injection. A null upper endpoint means that the check supplies no upper bound. A missing weight in an unscreened cell is unknown.

## Computation and hypotheses

Use X = Sp₈/B, Y = T*X and N = dim X = 16. Row r and column c mean i = r − c, j = r + c and dilation weight −2r. The calculation uses the principal-block comparison of [Bezrukavnikov–Lachowska](https://arxiv.org/abs/math/0609819) and the BGG description and equivariant symplectic Lefschetz action in [Hemelsoet–Voorhaar](https://arxiv.org/abs/2104.05113), Theorems 2.5–2.6 and Corollary 2.18. For the quantum interpretation assume odd root order ℓ > 8 and the standard localization and Hochschild comparison hypotheses.

At c = 0 the Hodge entries are the coefficients of the Weyl length polynomial with exponents 1,3,5,7. Their representations are trivial. Reflection sends (r,c) to (16−c,16−r), giving the other edge. The two edges meet once.

For the BGG calculation let u have the 16 positive-root weights and n the negatives. Use the following identity of Cartan characters.

```text
V = sum over 0 ≤ h ≤ c of Sym^(c−h)(u) ⊗ ∧^h(u) ⊗ ∧^(j−h)(n).
```

For dominant λ the degree-k term has dimension dₖ given by summing the multiplicities of w(λ+ρ)−ρ in V over Weyl elements of length k, with ρ = (4,3,2,1). In this fixed summand the Hochschild degree is k+j−2r = k−i. Negative Hochschild vanishing gives exactness in every degree below i. Starting with rank −1 equal to zero, the rank leaving degree k < i equals dₖ minus the incoming rank. If uᵢ denotes dᵢ minus the incoming rank at i, the multiplicity lies between max(0,uᵢ−dᵢ₊₁) and uᵢ. This argument avoids computing the outgoing matrices.

At (13,1) the three neighboring dimensions for ω₂ are (0,1,0). At (14,2) they are (1,2,0), with all earlier terms zero, so the incoming rank is one. The corresponding triple for ω₄ is (0,1,0). Exhaustive screening excludes all other nontrivial summands in the two positions. Reflection gives (15,3).

Finally, at fixed i, multiplicities increase weakly toward j = 16. The verifier takes the largest applicable lower bound separately for each position and weight, then sums once per position. These bounds use neither an assumed invariant dimension nor a graded comparison with an isospectral fiber.
