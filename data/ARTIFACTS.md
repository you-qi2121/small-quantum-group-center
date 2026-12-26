# Data, code and verification files

All recovered computational artifacts used by this atlas are stored in this
repository. The website's record links point here, not to private conversations
or external data repositories. Bibliographic attribution remains in
[PROVENANCE.md](../PROVENANCE.md).

| Material | Repository files | Verification scope |
| --- | --- | --- |
| Catalog of all 45 block records | [JSON](centers.json), [CSV](centers.csv), [SQLite](centers.sqlite) | Table and representation dimensions checked for consistency; evidence status retained per record. |
| 41 imported computation tables | [TeX tables and upstream license](upstream/) | Exact imported tables; original BGG computations have not been rerun here. |
| sl6 b=2 | [Certificate](../packages/legacy/SL6_B2_CERTIFICATE.json), [checker](../packages/legacy/certify_sl6_b2.py) | Stored matrix compositions, nonzero minors and support are checked on each publication build. The rational-map audit is read from the saved report. |
| sl6 b=3 | [Certificate](../packages/legacy/SL6_B3_CERTIFICATE.json), [checker](../packages/legacy/certify_sl6_b3.py), [saved check log](../packages/legacy/SL6_B3_CERTIFICATE_check.log) | Recovered project certificate and saved check; not rerun by the publication workflow. |
| sl7 support | [Audit data](../packages/legacy/sl7_support_audit.json), [checker](../packages/legacy/verify_sl7_support.py) | Support calculation only; not a full-center equality certificate. |
| Shared computation files | [Code, NPZ matrices, JSON records, maps and audit reports](../packages/legacy/) | Recovered files preserved with their original bytes. |
| Original archive inventory | [SHA-256 inventory](code_inventory.json), [earlier b2 versions](../archive/b2/) | Every inventoried file is checked against its archived hash before publication. |
| Rank packages | [sl2](../downloads/sl2.zip), [sl3](../downloads/sl3.zip), [sl4](../downloads/sl4.zip), [sl5](../downloads/sl5.zip), [sl6](../downloads/sl6.zip), [sl7](../downloads/sl7.zip), [sl8](../downloads/sl8.zip) | Include recovered backend, catalog, tables and documentation; ZIP contents must match repository files. |

## Recovered flag-induction archive

[Original code, matrices and support data](../packages/flag_induction/) are
available with a [SHA-256 inventory](flag_inventory.json). All 149 imported
files retain their original bytes; the accompanying manuscript PDF is omitted.

- sl6: [rerun certificate](verification/sl6/FLAG_INDUCTION_SL6_CERTIFICATE.json), [matrix inputs](verification/sl6/FLAG_SL6_BGG_INPUTS.json).
- sl7: [rerun certificate](verification/sl7/FLAG_INDUCTION_SL7_CERTIFICATE.json), [matrix inputs](verification/sl7/FLAG_POSITIVE_HH_CERTIFICATE.json).

Original-matrix minors modulo 1000003, stored compositions and source/cache hashes checked; exhaustive Pieri/BWB support regenerated. Saved rational PBW audits are read, not reconstructed.
Both verifiers run on every publication build. See the [reproduction guide](../README.md#recovered-flag-induction-certificates) for premises and commands.

## sl8 completed computation

[Completed aggregate certificate](verification/sl8/FLAG_INDUCTION_SL8_CERTIFICATE.json),
[all 68 ranks](verification/sl8/SL8_VERIFIED_RANKS.csv),
[proof report](verification/sl8/SL8_FINAL_REPORT.md), and
[original source and case witnesses](../downloads/sl8-proof-source.zip).
All 68 obligations are verified; the principal-block center is G-invariant
and has dimension 4,782,969 under the stated premises. Publication checks the
complete saved evidence. The full numerical replay is separate; see
[reproduction instructions](../packages/sl8/README.md).

## SL9–SL11 verification

[Support calculation and BGG scripts](https://github.com/you-qi2121/small-quantum-group-center/tree/main/verification/sl9-sl11)
cover the principal-block argument in sizes 9–11. The guide lists the
inputs, expected outputs and commands for running the 79 new BGG checks
independently of the publication workflow.

## B4 computation and differential certificates

All 153 entries of the B₄ principal block are determined under the graded Cartan comparison. Its dimension is 13,122, with 6,561 trivial summands, 625 copies of the 9-dimensional vector representation and 26 copies of the 36-dimensional adjoint. See the [two Cartan multiplicity tables](verification/b4/cartan.md). See also the [proof and scope](verification/b4/README.md), [low-degree certificates](verification/b4/differential-certificate.json), [higher BGG certificates](verification/b4/higher-bgg.json), [combined computation](verification/b4/certified-computation.json) and [verifier](https://github.com/you-qi2121/small-quantum-group-center/blob/main/tools/verify_b4.py).

## D₄ singular blocks

The [singular block evidence](verification/d4-singular/README.md) links the seven representative rank files. The [verifier](../tools/d4_singular.py) reconstructs all matrices and checks the catalog for every nonempty standard subset. Both B₄ and D₄ use [orthogonal coefficients](../tools/orthogonal_coefficients.py) and [rational BGG elimination](../tools/rank_four_bgg.py). The [B₄ incoming profiles](verification/b4/incoming-ranks.json) cover every interior position up to reflection.

## C₃ singular blocks

The [C₃ calculation](verification/c3-singular/README.md) covers all seven nonempty standard parabolic subsets, with node 3 long. Run `python tools/c3_singular.py` to check all singular ranks and independently reproduce the published principal and J = {1,2} tables.

## C₄ principal block

The [certificate](verification/c4/certified-computation.json) gives all 153 cell dimensions and the propagated multiplicity bounds. The [rank file](verification/c4/differential-ranks.json) covers 354 BGG weight complexes. The [Cartan tables](verification/c4/cartan-multiplicities.json) give the three nonzero multiplicity distributions under the [graded comparison](verification/c4/cartan.md). See the vanishing arguments for the [adjoint](verification/c4/adjoint.md), [315](verification/c4/c4_315.md) and [308](verification/c4/c4_308.md), the [diagonal and sign tests](verification/c4/sign.md), the [midpoint calculations](verification/c4/midpoints.md) and [replay instructions](verification/c4/README.md#reproduce-the-results).
