# Data conventions

`centers.json` is the canonical catalog. SQLite and CSV are generated exports.
Every row identifies a block, not the entire center of the whole quantum group.
Type A rank is m-1. Parabolic subset J uses the source's simple-root numbering.
Table row r and column c are the manuscript coordinates (a,b)=(r,c).
The cohomology degrees are (i,j)=(a-b,a+b). The atlas uses numbered
superscripts to link cells with known nontrivial constituents to their notes.
The internal fiber degree is -i-j. Null denotes an unknown entry or total.
Missing cells outside the triangular table are not extra computed entries.
Highest weights in the upstream tables are expressed in simple-root coordinates;
they are NOT Dynkin labels. Original TeX is preserved to avoid notation loss.
The G-action and the Lefschetz sl_2-action are different actions.

The canonical JSON and SQLite record JSON include a nontrivial_cells list for
each block with nontrivial constituents. Each entry records the zero-based
row and column and the full G-module decomposition of that cell. Each
constituent carries its simple-root weight vector, multiplicity, and
irreducible dimension. The zero vector denotes the trivial module.
Published entries come from the pinned TeX representation tables. D4 and F4
entries come from the BGG receipt and its Lefschetz reflections. Run
tools/annotate_nontrivial_cells.py to regenerate these annotations; the
atlas validator checks each cell dimension and each aggregate multiplicity.

The D4 principal-block table is complete. Its center has dimension 2,961
and its invariant center has dimension 2,401. The F4 record is partial.
Its representation list covers the exact cells, and its full dimensions
are null. The JSON field `invariant_dimension_lower_bound` records the
affine Springer bound. The `dimension_lower_bound` field also includes
certified nontrivial constituents.
See [the D4/F4 calculation](verification/d4-f4/README.md) for the proof and scope.
SL6/SL7 flag-induction certificates are recovered and rerun. Their full-center
dimensions also follow from the Type A theorem and references below.
A full bigraded table is not bundled; matrix-input certificates are not such a table.

See [Data, code and verification files](ARTIFACTS.md) for the repository inventory and verification limits.

## Type A theorem

Under odd root order ell > m and gcd(ell,m) = 1, every block center of u_q(sl_m) is G-invariant and isomorphic as a vector space to DH_m^{W_P}. The algebra structure uses the transported operator product with the Todd correction. See [Hemelsoet–Lachowska–Qi, preliminary G-invariance manuscript](../assets/papers/G_invariance_of_center.pdf), Theorem 1.1 and Corollary 6.3, together with the [principal](https://arxiv.org/abs/2612.22500) and [singular](https://arxiv.org/abs/2612.35117) companion papers. The preliminary manuscript is being proofread; its arXiv submission is forthcoming. Computational statuses in the catalog retain their original evidence scope.

## B4 partial record

All 153 entries of the B₄ principal block are determined under the graded Cartan comparison. Its dimension is 13,122, with 6,561 trivial summands, 625 copies of the 9-dimensional vector representation and 26 copies of the 36-dimensional adjoint. See the [two Cartan multiplicity tables](verification/b4/cartan.md). The [combined computation](verification/b4/certified-computation.json) records the full dimension of 13,122. The catalog representation list covers these exact cells. The field `propagated_multiplicity_bounds` now gives all nonzero multiplicities. The [higher BGG data](verification/b4/higher-bgg.json) record the ranks and multiplicities for every candidate weight in each of the 37 earlier calculations. The [additional ranks](verification/b4/additional-bgg.json) complement the [two full tables](verification/b4/cartan-multiplicities.json) in columns four through seven.

## D₄ singular blocks

The 15 nonempty standard subsets have separate records. Node 2 is central and triality permutes nodes 1, 3 and 4. The [seven representative calculations](verification/d4-singular/README.md) include the parabolic hypotheses and individual rank files. Counts of subsets do not specify counts of inequivalent blocks.

## C₃ singular blocks

The [C₃ calculation](verification/c3-singular/README.md) covers all seven nonempty standard parabolic subsets, with node 3 long. Run `python tools/c3_singular.py` to check all singular ranks and independently reproduce the published principal and J = {1,2} tables.

## C₄ principal block

The [C₄ certificate](verification/c4/certified-computation.json) includes 33 edge totals and 120 interior decompositions. The catalog counts all 153 cells. The [multiplicity tables](verification/c4/cartan-multiplicities.json) give 6,561 trivial summands and 417 and 162 copies of L(ω₂) and L(ω₄), respectively. These account for the full dimension 24,624 under the [stated comparisons](verification/c4/README.md#computation-and-hypotheses). The [rank file](verification/c4/differential-ranks.json) records both adjacent ranks for 354 BGG weight complexes. See [the last 25 entries](verification/c4/midpoints.md) for the completeness argument.
