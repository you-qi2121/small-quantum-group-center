# Small Quantum Group Center Atlas

Research website and downloadable catalog of the G-structure on
the center of the principal block, together with singular blocks and other types.

Open `index.html` directly, or run `python -m http.server 8000` and visit
http://localhost:8000. The website needs no build step or external service.

## Type A theorem and references

For G = SL_m(C), m >= 2, and q of odd order ell > m with gcd(ell,m) = 1 (with K_i^ell = 1), every block center is G-invariant. For a block with Young stabilizer W_P, its center is isomorphic as a vector space to DH_m^{W_P}. The algebra structure is the transported differential-operator product with the Todd correction; the correction is the identity for the principal block. The geometric bigrading is z_P^{a,b} = (DH_m^{W_P})^{N_P-a,b}, where N_P = dim(G/P).

Sources by Nicolas Hemelsoet, Anna Lachowska and You Qi:

- [G-invariance of small quantum group centers in type A](assets/papers/G_invariance_of_center.pdf), Theorem 1.1 and Corollaries 6.2–6.3. Preliminary manuscript dated 23 December 2026; proofreading in progress, arXiv submission forthcoming.
- [On the principal block center of u_q(sl_m) and diagonal coinvariants](https://arxiv.org/abs/2612.22500).
- [On the singular block center of u_q(sl_m) and diagonal coinvariants](https://arxiv.org/abs/2612.35117).

The theorem applies in every rank. The catalog and certificate labels below describe the separately available computational evidence.

## Pages

0. Introduction: `index.html`
1. Type A principal blocks (records for m=2,…,8 and verification through m=11): `type-a.html`
2. Type A singular blocks: `singular.html`
3. Type B — `type-b.html`
4. Type C — `type-c.html`
5. Type D — `type-d.html`
6. Exceptional Types — `exceptional.html`
7. References and computation methods — `references.html`

Each family lists principal blocks first and shows singular blocks when available.
Earlier links to records on `other-types.html` forward to the corresponding family.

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
also lists that PDF. The completed sl8 certificate is published in `data/verification/sl8`: all
68 obligations verified, no unresolved or rejected cases, and trivial final
SL8 support. Under the stated hypotheses, the full center is G-invariant
and has dimension 9^7 = 4,782,969. The old nine-case certificate is historical.
See [SL8 verification and reproduction](packages/sl8/README.md).

```sh
python -m packages.sl6 verify-flag --output run-sl6-flag
python -m packages.sl7 verify-flag --output run-sl7-flag
python -m packages.sl8 verify-certificate
```

Both verifiers passed on recovery: two matrix inputs for sl6 and thirteen for
sl7, plus exhaustive support. Fresh outputs are in `data/verification`.
Original-matrix minors modulo 1000003, stored compositions and source/cache hashes checked; exhaustive Pieri/BWB support regenerated. Saved rational PBW audits are read, not reconstructed.
G-invariance uses the stated flag-projection, duality and Hochschild-comparison
premises. The totals 16807 and 262144 additionally use the manuscript
invariant-center formula. Full bigraded tables are not bundled.
On Windows the runner disables only unavailable peak-memory telemetry;
GitHub Actions runs the original verifier with native Linux resource telemetry.

## SL9–SL11 verification

Under the stated hypotheses, the G-action on each principal-block center
is trivial. Flag and Grassmannian projections reduce the last possible
nonzero weight in size eleven to 56 BGG checks in size five and 23 in
size six. The [verification scripts and instructions](https://github.com/you-qi2121/small-quantum-group-center/tree/main/verification/sl9-sl11)
list the earlier results used as inputs. Run the three Node.js scripts
separately from the publication workflow.

## Data

JSON is canonical; CSV and SQLite are portable exports. Null means unknown.
See `data/README.md` for grading and highest-weight conventions.
Run `python tools/validate.py` for data, source inventory, and link checks.

## Automatic synchronization

The atlas repository is the source of record. Every push to `main` triggers
`.github/workflows/publish.yml`. It regenerates CSV and SQLite from
`data/centers.json`, builds the pages and all seven downloads, checks their
consistency and original source hashes, and reruns the recovered sl6 b=2 stored
witness checker and both sl6/sl7 flag-induction verifiers, and the sl8 completed-evidence checker (without repeating the full numerical SL8 computation). Only a successful build is deployed to GitHub Pages; a failed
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

## B4 principal block

All 153 entries of the B₄ principal block are determined under the graded Cartan comparison. Its dimension is 13,122, with 6,561 trivial summands, 625 copies of the 9-dimensional vector representation and 26 copies of the 36-dimensional adjoint. See the [two Cartan multiplicity tables](data/verification/b4/cartan.md). See also the [calculation](data/verification/b4/README.md) and [higher BGG certificates](data/verification/b4/higher-bgg.md). Run `python tools/verify_b4.py` to reproduce the B₄ results with the Python standard library.

## D₄ singular blocks

The [Type D page](https://you-qi2121.github.io/small-quantum-group-center/type-d.html#singular) lists all 15 nonempty standard parabolic subsets. Node 2 is central. Seven calculations up to triality give the bigraded dimensions and constituents. See the [parabolic computations](data/verification/d4-singular/README.md) for the hypotheses and exact ranks. Run `python tools/d4_singular.py` to repeat the calculations.

## C₃ singular blocks

The [C₃ calculation](data/verification/c3-singular/README.md) covers all seven nonempty standard parabolic subsets, with node 3 long. Run `python tools/c3_singular.py` to check all singular ranks and independently reproduce the published principal and J = {1,2} tables.

## C₄ principal block

The [Type C page](https://you-qi2121.github.io/small-quantum-group-center/type-c.html#c4-principal) gives the decompositions of all 153 cells. Under the [geometric and graded comparisons](data/verification/c4/README.md), the principal block has dimension **24,624**. It contains 6,561 trivial summands, 417 copies of the 27-dimensional L(ω₂) and 162 copies of the 42-dimensional L(ω₄). The [last 25 entries](data/verification/c4/midpoints.md) contribute 266 trivial summands. Run `python tools/verify_c4.py` to [reproduce the calculation](data/verification/c4/README.md#reproduce-the-results).
