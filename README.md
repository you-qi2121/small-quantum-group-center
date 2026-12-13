# Small Quantum Group Center Atlas

Four-page research website and downloadable catalog of the G-structure on
the center of the principal block, together with singular blocks and other types.

Open `index.html` directly, or run `python -m http.server 8000` and visit
http://localhost:8000. The website needs no build step or external service.

## Pages

0. Introduction: `index.html`
1. Type A principal blocks (sl_m, m=2,...,7): `type-a.html`
2. Type A singular blocks: `singular.html`
3. Other Lie types: `other-types.html`

## Code and verification

Install `requirements.txt`, then use `python -m packages.sl6 list-code`.
Six rank-specific Python packages use a shared, unchanged legacy backend.
`python -m packages.sl6 run --script certify_sl6_b2.py --output run-sl6-b2`
checks recovered b=2 matrix witnesses. This is not a full-center proof check.
`python -m packages.sl7 run --script verify_sl7_support.py --output run-sl7-support`
checks the older support calculation only. Larger scripts can require several GiB.

`data/code_inventory.json` records archive origins and SHA-256 hashes.
`archive/b2` retains superseded original versions. Originals outside this repo
have not been modified. `data/upstream` contains pinned Hemelsoet–Voorhaar
tables with their upstream GPL license. Their software is linked, not relabeled
as project-authored code. No new license is imposed on the user's original code.

## Evidence gap

The project report establishes full G-invariance for sl6 and sl7, but its later
`typeA_flag_induction_verified_2026-12-13.zip` was not available through the
downloadable chat attachments recovered here. The website labels these as
project-reported verification. The b2/b3 archives are available and bundled.
Do not promote full-center results to locally reproduced until that archive
and its complete verifier pass. Higher-rank proposed proofs are not included.

## Data

JSON is canonical; CSV and SQLite are portable exports. Null means unknown.
See `data/README.md` for grading and highest-weight conventions.
Run `python tools/validate.py` for data, source inventory, and link checks.

## Acknowledgments

We gratefully acknowledge the support of the Simons Collab-JHU Researcher Workspace provided by OpenAI and the National Science Foundation (DMS-2401376).

Webpage created and maintained by Nicolas Hemelsoet, Anna Lachowska and You Qi using Codex.
