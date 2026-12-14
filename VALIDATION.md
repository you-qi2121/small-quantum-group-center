# Validation on 2026-12-13

- All 45 catalog records have unique identifiers and source links.
- Every complete imported table sums to its stated dimension; representation
  multiplicity times dimension gives the same total. Invariant counts agree.
- SQLite row count, local page links, seven downloadable ZIPs, and 348 source
  inventory entries (including archived revisions) passed validation.
- The packaged SL6 interface successfully ran `certify_sl6_b2.py` in a fresh
  output directory with NumPy and SymPy 1.14.0. All stored compositions and
  23 positive-size nonzero minors passed; complete b=2 support was audited
  for a=2,...,15. This checks saved finite-field witnesses and recorded
  rational-map provenance, not a fresh reconstruction of all rational maps.
- The recovered flag archive has 149 unchanged computational files. Both sl6/sl7
  flag-induction verifiers passed (2 and 13 matrix inputs respectively).
  Original-matrix minors modulo 1000003, stored compositions and source/cache hashes checked; exhaustive Pieri/BWB support regenerated. Saved rational PBW audits are read, not reconstructed.
- The earlier b=3 checker and standalone SL7 support script were not rerun.
- G-invariance retains the stated geometric premises; total dimensions also
  use the manuscript invariant-center formula.

To repeat catalog validation: `python tools/validate.py`.

The sl8 partial verifier checks 9 of 68 obligations (59 remain), exact integer
zero compositions, nonzero minors modulo 1009 and source/artifact hashes.
The catalog retains an unknown full dimension and unresolved G-action;
4,782,969 is the invariant dimension from the manuscript formula.
