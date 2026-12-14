# Data conventions

`centers.json` is the canonical catalog. SQLite and CSV are generated exports.
Every row identifies a block, not the entire center of the whole quantum group.
Type A rank is m-1. Parabolic subset J uses the source's simple-root numbering.
Table row r has i+j=2r; column c has j-i=2c, hence (i,j)=(r-c,r+c).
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
Published entries come from the pinned TeX representation tables. D4
entries come from the BGG receipt and its Lefschetz reflections. Run
tools/annotate_nontrivial_cells.py to regenerate these annotations; the
atlas validator checks each cell dimension and each aggregate multiplicity.

The D4 and F4 records contain partial principal-block tables. For D4 the
original pinned table covers 38 entries of subtotal 644, and Hodge and
Lefschetz calculations add nine. F4 starts with 49 Hodge and Lefschetz
entries. Both tables include new BGG entries and their Lefschetz reflections.
The representation lists for these two records cover the exact
cells only. The full dimensions are null. The JSON field
`invariant_dimension_lower_bound` records the affine Springer bound.
The `dimension_lower_bound` field adds the known nontrivial constituents.
See [the D4/F4 calculation](verification/d4-f4/README.md) for the proof and scope.
SL6/SL7 flag-induction certificates are recovered and rerun. Their full-center
dimensions remain conditional on the manuscript's invariant dimension theorem.
A full bigraded table is not bundled; matrix-input certificates are not such a table.

See [Data, code and verification files](ARTIFACTS.md) for the repository inventory and verification limits.
