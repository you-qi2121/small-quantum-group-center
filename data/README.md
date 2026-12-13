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

The partial D4 source prints a subtotal as 'all'; we deliberately leave its
total dimension null. Importing a published table is not rerunning its proof.
SL6/SL7 flag-induction certificates are recovered and rerun. Their full-center
dimensions remain conditional on the manuscript's invariant dimension theorem.
A full bigraded table is not bundled; matrix-input certificates are not such a table.

See [Data, code and verification files](ARTIFACTS.md) for the repository inventory and verification limits.
