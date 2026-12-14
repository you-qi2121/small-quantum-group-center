# Small Quantum Group Center Atlas

Five-page research website and downloadable catalog of the G-structure on
the center of the principal block, together with singular blocks and other types.

Open `index.html` directly, or run `python -m http.server 8000` and visit
http://localhost:8000. The website needs no build step or external service.

## Pages

0. Introduction: `index.html`
1. Type A principal blocks (sl_m, m=2,...,8): `type-a.html`
2. Type A singular blocks: `singular.html`
3. Other Lie types: `other-types.html`
4. References and computation methods: `references.html`

## Code and verification

Install `requirements.txt`, then use `python -m packages.sl6 list-code`.
Seven rank-specific Python packages use a shared, unchanged legacy backend.
`python -m packages.sl6 run --script certify_sl6_b2.py --output run-sl6-b2`
checks recovered b=2 matrix witnesses. This is not a full-center proof check.
`python -m packages.sl7 run --script verify_sl7_support.py --output run-sl7-support`
checks the older support calculation only. Larger scripts can require several GiB.

`data/code_inventory.json` records archive origins and SHA-256 hashes.
`archive/b2` retains superseded original versions. Originals outside this repo
have not been modified. `data/upstream` contains pinned Hemelsoet–Voorhaar
tables with their upstream GPL license. Their software is linked, not relabeled
as project-authored code. No new license is imposed on the user's original code.

## Recovered flag-induction certificates

The computational contents of `typeA_flag_induction_verified_2026-12-13.zip`
are now in `packages/flag_induction`: 149 files preserved byte-for-byte and
checked against `data/flag_inventory.json`. Only the accompanying manuscript
PDF is omitted; the inventory records this omission. The original manifest
also lists that PDF. The sl8 partial data is exposed in the catalog and rank download. A fresh
partial-certificate replay is saved in `data/verification/sl8`: 9 of 68
obligations verified, with 59 remaining. This does not prove sl8 G-invariance
or determine the full center dimension. The invariant dimension 9^7 uses
the manuscript invariant-center formula; unresolved support candidates
are not evidence of nonzero cohomology.

```sh
python -m packages.sl6 verify-flag --output run-sl6-flag
python -m packages.sl7 verify-flag --output run-sl7-flag
python -m packages.sl8 verify-obstructions --output run-sl8-obstructions
```

Both verifiers passed on recovery: two matrix inputs for sl6 and thirteen for
sl7, plus exhaustive support. Fresh outputs are in `data/verification`.
Original-matrix minors modulo 1000003, stored compositions and source/cache hashes checked; exhaustive Pieri/BWB support regenerated. Saved rational PBW audits are read, not reconstructed.
G-invariance uses the stated flag-projection, duality and Hochschild-comparison
premises. The totals 16807 and 262144 additionally use the manuscript
invariant-center formula. Full bigraded tables are not bundled.
On Windows the runner disables only unavailable peak-memory telemetry;
GitHub Actions runs the original verifier with native Linux resource telemetry.

## Data

JSON is canonical; CSV and SQLite are portable exports. Null means unknown.
See `data/README.md` for grading and highest-weight conventions.
Run `python tools/validate.py` for data, source inventory, and link checks.

## Automatic synchronization

The atlas repository is the source of record. Every push to `main` triggers
`.github/workflows/publish.yml`. It regenerates CSV and SQLite from
`data/centers.json`, builds the pages and all seven downloads, checks their
consistency and original source hashes, and reruns the recovered sl6 b=2 stored
witness checker and both sl6/sl7 flag-induction verifiers, and the sl8 partial obstruction verifier. Only a successful build is deployed to GitHub Pages; a failed
build leaves the previous website live. Pull requests run the checks without
publishing. The workflow can also be started manually in GitHub Actions.

Add new results, source references, verifier code and certificates to this
repository, update `data/centers.json` and its `snapshot_date`, then push.
The build does not fetch results from other chats or local folders and does not
upgrade evidence labels automatically. New mathematical claims need their own
explicit verification checks before being labeled locally reproduced.

In a clean checkout, run `python tools/sync_site.py --check-certificates` to
reproduce the publication build. It stages the website in `_site` and records
the source commit, catalog hash and check scope in `data/build-status.json` on
the deployed site. That build report does not certify every result in the atlas.

## Acknowledgments

We gratefully acknowledge the support of the Simons Collab-JHU Researcher Workspace provided by OpenAI and the National Science Foundation (DMS-2401376).

Webpage created and maintained by Nicolas Hemelsoet, Anna Lachowska and You Qi using Codex.
