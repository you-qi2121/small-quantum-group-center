# Completed SL6 b=3 certificates

The entire b=3 column, a=3,...,15, is G-trivial by 42 independent exact
BGG matrix calculations plus eight diagram-dual cases. This package does
not claim full z_0=z_0^G for SL6, SL7 or SL8.

## Start here

- TYPE_A_B3_PROGRESS_2026-12-13.md: result, complete rank table, proof and scope.
- SL6_B3_CERTIFICATE.txt: readable aggregate result.
- SL6_B3_CERTIFICATE.json: selected minor rows/columns, determinants,
  source hashes, rational operator provenance and exact coverage.
- WORKING_JOURNAL.md: continuing research record and earlier corrections.
- MANIFEST_B3.json: hashes for the current package.

## Run

Requirements: Python 3.10+, NumPy, SymPy. No network or SageMath is needed.
Run from the extracted typeA_z0_project folder:

~~~bash
python reproduce_sl6_b3.py --certificates-only
python reproduce_sl6_b3.py
python reproduce_sl6_b3.py --rebuild-maps
~~~

The first checks the supplied minors and provenance, the second rebuilds
matrices, and the third also rebuilds rational maps. The largest matrix
has 26,712 rows and 7,165 columns; allow several GiB of free memory.

For one case:

~~~bash
python verify_typeA_center_bgg.py --a 12 --b 3 --label theta --outgoing-only
python verify_typeA_center_bgg.py --a 11 --b 3 --label 2omega3 \
  --cache sl6_2omega3_bgg_maps_full.jsonl --outgoing-only
~~~

## Mathematical and code components

- MODULE_NORMAL_FORM.md / typeA_normal_form.py: free integral module and
  actual mixed B-action.
- UNIFORM_B3_SUPPORT_LEMMA.md: uniform six-type support theorem.
- BGG_STRUCTURAL_SHORTCUTS.md: negative-HH exactness and diagram symmetry.
- BGG_B3_PROOF_FRAMEWORK.md: assembly of the proof.
- VERMA_LEADING_DIAMOND_AUDIT.md: independent exact operator-audit review.
- typeA_bgg_general_cache.py: rational maps and exact singular-vector/
  Verma-Hom/leading-term diamond certificates.
- verify_typeA_center_bgg.py: genuine BGG matrices and modular minors.
- certify_sl6_b3.py: independent minor and provenance checker.

All four new full nonadjoint caches contain 3,708 edges and 9,234 checked
diamonds, with integral coefficients. The early partial omega2+omega4
records are explicitly matched to a full audited cache. The old
MANIFEST.json and SL6_B2_CERTIFICATE.json bind the historical adjoint audit;
they differ from the current MANIFEST_B3.json.

SL6_B4_EXPLORATORY_SHORTLIST.md and associated code/data describe support
only. They make no b=4 cohomology claim.
