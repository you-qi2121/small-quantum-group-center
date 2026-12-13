# Data, code and verification files

All recovered computational artifacts used by this atlas are stored in this
repository. The website's record links point here, not to private conversations
or external data repositories. Bibliographic attribution remains in
[PROVENANCE.md](../PROVENANCE.md).

| Material | Repository files | Verification scope |
| --- | --- | --- |
| Catalog of all 44 block records | [JSON](centers.json), [CSV](centers.csv), [SQLite](centers.sqlite) | Table and representation dimensions checked for consistency; evidence status retained per record. |
| 41 imported computation tables | [TeX tables and upstream license](upstream/) | Exact imported tables; original BGG computations have not been rerun here. |
| sl6 b=2 | [Certificate](../packages/legacy/SL6_B2_CERTIFICATE.json), [checker](../packages/legacy/certify_sl6_b2.py) | Stored matrix compositions, nonzero minors and support are checked on each publication build. The rational-map audit is read from the saved report. |
| sl6 b=3 | [Certificate](../packages/legacy/SL6_B3_CERTIFICATE.json), [checker](../packages/legacy/certify_sl6_b3.py), [saved check log](../packages/legacy/SL6_B3_CERTIFICATE_check.log) | Recovered project certificate and saved check; not rerun by the publication workflow. |
| sl7 support | [Audit data](../packages/legacy/sl7_support_audit.json), [checker](../packages/legacy/verify_sl7_support.py) | Support calculation only; not a full-center equality certificate. |
| Shared computation files | [Code, NPZ matrices, JSON records, maps and audit reports](../packages/legacy/) | Recovered files preserved with their original bytes. |
| Original archive inventory | [SHA-256 inventory](code_inventory.json), [earlier b2 versions](../archive/b2/) | Every inventoried file is checked against its archived hash before publication. |
| Rank packages | [sl2](../downloads/sl2.zip), [sl3](../downloads/sl3.zip), [sl4](../downloads/sl4.zip), [sl5](../downloads/sl5.zip), [sl6](../downloads/sl6.zip), [sl7](../downloads/sl7.zip) | Include recovered backend, catalog, tables and documentation; ZIP contents must match repository files. |

## Missing full-center verification archive

The full sl6/sl7 flag-induction archive
`typeA_flag_induction_verified_2026-12-13.zip` has not been recovered. Its results
remain labeled project-reported. The b=2/b=3 and support artifacts above do not
replace that archive or establish a fresh full-center verification.
