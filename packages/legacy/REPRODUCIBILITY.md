# Type A center: low columns and the SL6 b=2 certificate

This package records work completed on 2026-12-13.

## Results and limits

- For every sl_m, the b=1 column of the principal-block center is G-trivial.
- For every sl_m, the only possible nontrivial type in b=2 is the adjoint.
- For sl6, the entire b=2 column is G-trivial. All ten nonzero center-degree adjoint chain groups were handled by exact BGG rank certificates.
- Full equality z_0=z_0^G is not established here for sl6, sl7 or sl8.

Start with TYPE_A_PROGRESS_2026-12-13.md. The uniform proof is in UNIFORM_B1_B2_SUPPORT_LEMMA.md; the integral module construction is proved in MODULE_NORMAL_FORM.md. WORKING_JOURNAL.md preserves the history and explicitly corrects earlier unsupported matching arguments.

## Reproduction

Tested with Python 3.12.16, NumPy 2.3.5 and SymPy 1.14.0. A dependency file is included.

From this directory, run:

    python reproduce_sl6_b2.py

This audits the exact PBW operators and integral module, rebuilds all ten bidegree matrices, and checks all rank witnesses. It saves per-bidegree JSON, NPZ and text outputs and the consolidated SL6_B2_CERTIFICATE files.

To rebuild the complete rational operator cache first:

    python reproduce_sl6_b2.py --rebuild-maps

To check only the stored matrix hashes, nonzero minors, modular compositions and exhaustive b=2 support:

    python certify_sl6_b2.py

The rank checker is a quick certificate check. The independent rational-map audit and integral module construction supply the characteristic-zero complex.

## Other checks

    python typeA_support_audit.py --n 6 --max-b 3 --output sl6_support_audit.json
    python verify_sl7_support.py
    python audit_uniform_support.py
    python audit_module_normal_form.py

The sl7 files certify support statements only. The signed-root checks through m=8 supplement a uniform proof; they are not full-center computations.

## Files

- typeA_normal_form.py: free integral basis and full mixed B-action, for general sl_m.
- typeA_bgg_maps.py, typeA_shapovalov.py: PBW algebra and rational BGG maps.
- typeA_bgg_certificate.py: checked divisions, exact diamond identities, deterministic signs.
- audit_bgg_maps.py: independent singular-vector and diamond verification.
- verify_sl6_adjoint_b2.py: one specified adjoint b=2 BGG calculation.
- certify_sl6_b2.py: verifies stored nonsingular minor witnesses and compiles the full column result.
- reproduce_sl6_b2.py: complete reproduction driver.
- typeA_support_audit.py: integer characters and complete dominant inversion.
- verify_sl7_support.py: explicit rank-seven support entry point.
- SL6_B2_CERTIFICATE.json: complete support, rank and minor witnesses.
- sl6_a*_adjoint_b2_mod1000003.{json,npz,txt}: ten bidegree calculations.
- MANIFEST.json: sizes and SHA-256 hashes for the packaged files.

The historical ambient quotient and archived a9/a10 matrices are included because the independent audit scripts compare against them. The old quotient's restricted wedge-degree initialization is extended locally by its audit wrapper; it is not the production module for the new computations.

All mathematical source references and the distinction between proved statements, checked computations and unresolved goals are recorded in the main report and journal.

