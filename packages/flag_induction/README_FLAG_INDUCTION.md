# Reproducing the type-A flag-induction certificates

This package verifies `z_0 = z_0^G` through SL7 under the stated hypotheses:
the root of unity has odd order ell, with `ell > m` and `gcd(ell,m)=1`.
The SL6 proof uses two positive-Hochschild-degree BGG calculations at size
four. The SL7 proof uses those two calculations and eleven at size five,
together with the finite flag-projection support iteration.

The SL8 entry point verifies partial progress: nine of the sixty-eight
rank-six positive-Hochschild-degree obligations have been certified, and
fifty-nine remain. It does not assert the SL8 center equality.

For the mathematical result and interpretation, read
`TYPE_A_FLAG_INDUCTION_PROGRESS_2026-12-13.md`. The two main proof audits
are `FLAG_INDUCTION_THEORY_AUDIT.md` and `FLAG_INDUCTION_SUPPORT_V1.md`.

## 1. Environment and directory layout

Run the commands from the unpacked project directory, keeping all relative
paths intact, including `audit_bgg_block_validation/`.

The programs use Python 3.10 or later on a Unix-like system, with NumPy and
SymPy. The recorded environment was Python 3.12.16, NumPy 2.3.5, and
SymPy 1.14.0. Sage is not required. The support engine itself uses only
the Python standard library.

The quick proof checkers read the archived matrices and independently
check their selected minors, provenance, and compatibility. The rebuild
commands below additionally reconstruct the operator caches and matrices.
Rerunning a checker writes fresh derived certificate files in the project
directory.

## 2. Per-rank entry points

### SL6: two rank-four inputs

```bash
python3 verify_sl6_flag_induction.py
```

This independently verifies the two required matrix certificates and
regenerates the M=6 support calculation with removals enabled only at
size four. It explicitly keeps the size-five `k=2, lambda=2theta`
candidates. The expected result is `PASS`, with pair counts

```text
22, 139, 186, 86, 1
```

The outputs are `FLAG_INDUCTION_SL6_CERTIFICATE.json` and its `.txt`
summary. The subsidiary `FLAG_SL6_BGG_INPUTS.json` records precisely the
two size-four inputs; no size-five BGG input is used.

In the F-bundle convention the two maps have shapes 3 by 6 and 4 by 26,
with ranks 3 and 4. The saved Serre-dual E-module matrices have the reversed
shapes 6 by 3 and 26 by 4. Both conventions give the same two vanishing
statements.

### SL7: all thirteen inputs and full support regeneration

```bash
python3 verify_sl7_flag_induction.py
```

This calls `certify_flag_induction.py`. It checks all thirteen actual
BGG inputs, verifies that they discharge every support removal, and
regenerates the Pieri/BWB iteration from size one. The expected final
result is `PASS`, with before-removal pair counts

```text
31, 329, 710, 698, 260, 1
```

The outputs are `FLAG_INDUCTION_SL7_CERTIFICATE.json` and its `.txt`
summary. The checker verifies triviality of every degree-zero label at
sizes two through seven, not just the last stage. It also verifies that
the positive-degree window covers every exclusion required by the
induction theorem.

These thirteen inputs are two calculations on the size-four flag variety
and eleven on the size-five flag variety. The new proof does not require
the earlier large SL6 center matrices or completion of their individual
BGG columns.

### SL8: nine certified obstruction cases, fifty-nine remaining

```bash
python3 verify_sl8_flag_obstructions.py
```

This verifies the rank-six positive-HH cases

```text
k = 2, lambda = (2,0,0,0,0,-2), r = 3, s = 5,...,13.
```

The wrapper writes `SL8_FLAG_OBSTRUCTIONS_STATUS.json` and its `.txt`
summary; the earlier compact nine-row summary is
`flag_audit_sl6_r3_summary.json`. The nine cases are bound to the exact
support-obligation list, with the original matrix minors and the integer
adjacent compositions rechecked. The expected status is partial
completion: 9 of 68 obligations certified, 59 remaining, and no claim of
SL8 center invariance. The wrapper also checks the current SL7 certificate,
so rerun the SL7 entry point first if its lower-rank inputs were rebuilt.

The full list is in `flag_induction_support_v1_checks.json`:

| Rank-six highest weight | Required cases up to r/s exchange | Certified in this package | Remaining |
|---|---:|---:|---:|
| (2,0,0,0,0,-2) | 34 | 9 | 25 |
| (2,1,0,0,-1,-2) | 20 | 0 | 20 |
| (2,1,1,-1,-1,-2) | 14 | 0 | 14 |
| **Total** | **68** | **9** | **59** |

The support calculation has only 34 distinct unordered bidegrees, but
some bidegrees require more than one highest-weight multiplicity check.
The entire torus-weight condition at `2theta` includes all three labels.

## 3. Display the two exact integer inputs for SL6

```bash
python3 flag_sl4_explicit_minors.py
```

This evaluates the size-four operators over the rationals, checks that
every resulting matrix entry is an integer, and computes exact selected
determinants. The expected determinants are

```text
(r,s) = (3,3): 16
(r,s) = (3,4): 384
```

The complete integer matrices, basis labels, selected minors, and
determinants are written to `FLAG_SL4_EXPLICIT_INTEGER_MINORS.json`.
The matrices use the Serre-dual E convention described above. These are
exact integer calculations, rather than numerical estimates of rank.

This program uses the size-four row metadata and operator cache included
in the package. If those have been regenerated, rebuild the corresponding
two matrix records first using the next section.

## 4. Rebuild the thirteen BGG matrix calculations

With the archived, audited operator caches present, run:

```bash
python3 verify_flag_positive_hh.py --n 4
python3 verify_flag_positive_hh.py --n 5
```

An individual row can be selected, for example:

```bash
python3 verify_flag_positive_hh.py --n 5 --row 4,6
```

The default prime is 1000003. For every row the driver constructs both
actual adjacent matrices, checks their composition modulo the prime, and
records original-matrix pivot witnesses. It saves a `.json` record and
`.npz` arrays named

```text
flag_sl<n>_r<r>_s<s>_hh2_mod1000003
```

The rank summaries are `flag_sl4_positive_hh_summary.json` and
`flag_sl5_positive_hh_summary.json`.

The independent checker is:

```bash
python3 certify_flag_positive_hh.py
```

It imports neither the matrix-assembly routine nor the rank routine. It
reads the saved original arrays, checks source and cache hashes, evaluates
the selected square minors independently, and verifies that the two rank
lower bounds add to the middle chain dimension. The exact rational BGG
audit supplies the rational complex identity. This proves rational
vanishing for all thirteen rows.

Both adjacent ranks are used. In particular, the size-five rows `(4,6)`
and `(5,5)` have outgoing F-ranks 35 and 62, below their target dimensions
36 and 66. The incoming ranks 309 and 518 complete the rank sums 344 and
580. These positive-HH checks do not infer an incoming rank from the
negative-Hochschild-degree shortcut.

After rebuilding the rows, rerun the appropriate per-rank proof entry
point to refresh the combined certificate.

## 5. Rebuild the exact rational operator caches

The archived size-five cache contains all 444 edges and has 778 diamonds
checked by complete PBW expansion over the rationals. Rebuild or audit it
with:

```bash
python3 typeA_bgg_general_cache.py \
  --highest-weight 2,0,0,0,-2 \
  --minimum-target-length 1 \
  --cache flag_sl5_2theta_bgg_maps.jsonl \
  --diamond-check expanded
```

The size-four cache contains 58 edges and 63 expanded rational diamonds.
Its corresponding command is:

```bash
python3 typeA_bgg_general_cache.py \
  --highest-weight 2,0,0,-2 \
  --minimum-target-length 1 \
  --cache audit_bgg_block_validation/A3_2theta_block.jsonl \
  --diamond-check expanded
```

Each cache has `.metadata.json`, `.audit.json`, `.certificate.json`, and
`.signs.json` companions. The `expanded` option matters: the size-four
and size-five positive-HH checker explicitly requires this audit method.

Regenerate in dependency order: operator caches and audits, then BGG
matrix records, then the independent minor and per-rank proof certificates.
Audit files include derived metadata, so rebuilding them can change a
hash even when the underlying operators are unchanged. Refreshing the
dependent records keeps the provenance chain consistent.

## 6. Reproduce the support calculation alone

```bash
python3 flag_induction_support_v1.py
```

This writes the full M=7/M=8 support histories both with and without the
listed BGG removals, together with the small finite-check export. The
conditional M=8 pair counts are

```text
42, 687, 2140, 3328, 2777, 797, 4
```

The remaining degree-zero labels there are zero,
`omega_2+omega_6`, `omega_3+omega_5`, and `2omega_4`. These are support
upper bounds. The nine newly checked rank-six cases are recorded
separately; the baseline iteration does not silently remove them.

The M=6 support calculation using only the two size-four removals is:

```bash
python3 flag_induction_sl6_rank4_only_v1.py
```

The finite engine retains negative k, intersects dual labels at each
fixed bidegree, and uses `K_m = binom(M,2)-binom(m,2)`. It places no
incorrect individual cutoff `r,s <= N_m` on positive-HH bidegrees.
`FLAG_INDUCTION_SUPPORT_V1.md` explains the bounds and all finite lists.

After regenerating the full support export, rerun the SL8 obstruction
entry point to refresh its binding to that export. The nine row matrices
themselves need not be recomputed merely because a support-file hash
changed.

## 7. Dependencies to preserve in a minimal archive

Keep the relative paths and the source files named by every retained
certificate's `source_sha256` map. The quick checkers verify those hashes
even when they do not import the assembly code.

For the complete SL6/SL7 proof, preserve:

- The per-rank wrappers, `certify_flag_induction.py`,
  `certify_flag_positive_hh.py`, and `flag_induction_support_v1.py`.
- The two size-four and eleven size-five row `.json`/`.npz` pairs,
  and the size-four/size-five rational cache families listed above.
- The shared reconstruction sources `verify_flag_positive_hh.py`,
  `typeA_bgg_maps.py`, `typeA_bgg_certificate.py`,
  `typeA_shapovalov.py`, `audit_bgg_maps.py`,
  `typeA_bgg_general_cache.py`, `typeA_normal_form.py`,
  `typeA_streaming_normal_form.py`, `typeA_support_audit.py`, and
  `verify_sl6_adjoint_b2.py`.
- `flag_sl4_explicit_minors.py`, its exact integer output, the support
  JSONs, `type_A_flag_induction_source.txt`, and the mathematical reports
  and audits. Include the separate M=6 support wrapper and result if the
  smaller two-input proof is to be reproduced independently.

`verify_sl6_adjoint_b2.py` is a shared-code dependency for operator
evaluation and matrix rank helpers. Importing it in the new driver does
not launch its older SL6 computation.

To include the partial SL8 result, additionally preserve:

- `verify_sl8_flag_obstructions.py`, `flag_audit_summarize_n6_r3.py`,
  `flag_audit_positive_F_certificate.py`, and `flag_audit_positive_F.py`.
- `flag_induction_support_v1_checks.json` and
  `flag_audit_sl6_r3_summary.json`.
- The nine `flag_audit_sl6_2theta_r3_s5` through
  `flag_audit_sl6_2theta_r3_s13` certificate families: `.json`,
  `.incoming.integer.npz`, `.outgoing.integer.npz`, and `.bases.json.gz`.
- `sl6_2theta_bgg_maps_full.jsonl` and its audit/metadata/certificate/sign
  companions, plus the shared BGG sources already listed.

The partial SL8 checker verifies these saved integer matrices and their
original selected minors. Its supporting basis artifacts are also
hash-checked. No request to run all fifty-nine remaining cases is implied
by that entry point.

The earlier fourth-column proofs, code, and certificates remain preserved
as separate project results. Shared source dependencies are included in
this package at their existing certified hashes. The new flag-induction
proof requires no archived large SL6 fourth-column matrix arrays.
