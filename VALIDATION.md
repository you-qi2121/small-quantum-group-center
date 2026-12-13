# Validation on 2026-12-13

- All 44 catalog records have unique identifiers and source links.
- Every complete imported table sums to its stated dimension; representation
  multiplicity times dimension gives the same total. Invariant counts agree.
- SQLite row count, local page links, six downloadable ZIPs, and 348 source
  inventory entries (including archived revisions) passed validation.
- The packaged SL6 interface successfully ran `certify_sl6_b2.py` in a fresh
  output directory with NumPy and SymPy 1.14.0. All stored compositions and
  23 positive-size nonzero minors passed; complete b=2 support was audited
  for a=2,...,15. This checks saved finite-field witnesses and recorded
  rational-map provenance, not a fresh reconstruction of all rational maps.
- The full flag-induction archive for SL6/SL7 is missing. Its full proof
  verifiers were not run. The b=3 checker and SL7 support computation were
  not rerun during this website assembly.

To repeat catalog validation: `python tools/validate.py`.
