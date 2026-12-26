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

The completed SL8 certificate records PASS for all 68 required obligations,
with no unresolved or rejected cases and trivial final support. Publication
checks all 68 saved case bindings, rank sums, source hashes and the support
receipt. It does not repeat the full numerical computation. The catalog
records the completed G-invariance result and dimension 4,782,969 under the
stated geometric and root-of-unity hypotheses.

## D4 and F4 principal-block entries

`python tools/verify_d4_f4_edges.py` regenerates the Weyl length distributions,
exact Hodge and Lefschetz entries, and BGG chain dimensions. Catalog validation
checks the completed 91-cell D4 table, the partial F4 table, and the saved
modular rank and affine Springer bound arithmetic. Rank-four differential
replay runs separately using the instructions in
`data/verification/d4-f4/README.md`.

## Singular D₄ and principal B₄

The [D₄ singular verifier](tools/d4_singular.py) reconstructs the parabolic coefficient modules and checks integer compositions and rational ranks. It verifies all triality transports and all 15 standard singular records. [B₄](tools/verify_b4.py) additionally checks the incoming rank profiles on the full interior against the available higher BGG matrices. The geometric comparisons and Lefschetz action are mathematical inputs to these calculations.

## C₃ singular blocks

The [C₃ calculation](data/verification/c3-singular/README.md) covers all seven nonempty standard parabolic subsets, with node 3 long. Run `python tools/c3_singular.py` to check all singular ranks and independently reproduce the published principal and J = {1,2} tables.

## C₄ principal block

The [C₄ verifier](tools/verify_c4.py) replays 294 [BGG weight complexes](data/verification/c4/differential-ranks.json) at 50 interior positions through the midpoint. It checks the two integral differentials, zero composition, rational ranks and incoming ranks from negative Hochschild vanishing. At (11,4), (12,4), (11,5) and rows 5–10 of column 3 it checks every nontrivial candidate. In rows 4–10 of column 4 and at (10,5) it checks every candidate outside the three Cartan tables and the adjoint. All other sampled positions include every candidate.

The same verifier recomputes the [three Cartan tables](data/verification/c4/cartan-multiplicities.json), including both generation bounds, vanishing in total degree eleven for both fundamental representations and all overlaps with BGG. It verifies [adjoint vanishing](data/verification/c4/adjoint.md) by reducing all 79 generators of the signed tangent module. It compares the [certificate](data/verification/c4/certified-computation.json) and the catalog record. The [graded comparison](data/verification/c4/cartan.md) is the mathematical input for interpreting those tables. In the 25 cells outside the exhaustive weight calculation, additional summands remain open.
