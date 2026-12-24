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

The [combined B4 receipt](verification/b4/certified-computation.json) contains 43 exact cells with subtotal 789: 33 Hodge/Lefschetz edges and 10 interior entries certified by BGG differentials and reflection. The original 28 interior chain-space bounds are retained. Its exact-cell representation list is separate from `propagated_multiplicity_bounds`, which records known summands in unknown cells. Full dimensions stay null. The lower bounds remain 3,460 invariant and 783 nontrivial dimensions, giving 4,243 in total. See the [differential certificates and replay](verification/b4/differential-certification.md).
