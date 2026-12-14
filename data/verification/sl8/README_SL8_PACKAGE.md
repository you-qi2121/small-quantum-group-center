# SL8 exact proof package

The definitive status is `FLAG_INDUCTION_SL8_CERTIFICATE.json`. The report `SL8_FINAL_REPORT.md` explains the argument, and `SL8_VERIFIED_RANKS.csv` lists all 68 exact rank certificates. This package is produced only after the full aggregate verifier reports PASS.

## Which Python entrypoint checks which statement?

`verify_sl8_complete_v10.py` checks the complete G-invariance proof for SL8, including all 68 rank-six HH² obligations and the final flag induction. The historical `verify_sl8.py`, and the older `verify_sl2.py` through `verify_sl7.py` operator scripts, check the operator-side invariant-center calculations. Their names belong to the earlier stage of the project; the principal-block center equality is certified by the flag-induction entrypoints and aggregate.

For separate lower-size full proofs, use `verify_sl6_flag_induction.py` and `verify_sl7_flag_induction.py` in separate fresh extractions as explained below. The complete SL8 aggregate records the established range 2 through 8.

## Extract and verify

Extract every `typeA_sl8_core_*.zip` and `typeA_sl8_data_*.zip` archive into the same parent directory. Each archive contributes files to a common `typeA_z0_sl8` directory; these are independent ZIP archives, not binary fragments. Then run from that directory:

```bash
python verify_sl8_package_manifest.py
python verify_sl8_complete_v10.py --jobs 1 --output SL8_RECHECK.json
```

Use a fresh extraction for reproduction. The verifier writes a new support receipt with a runtime field, so running it changes that output file after the original manifest check. The complete mathematical check uses Python, NumPy, SymPy, and a C++17 compiler with OpenMP support (`g++`). Python package versions are pinned in `requirements_flag_induction.txt`.

The complete checker uses two isolated workers by default; pass `--jobs 1` for sequential execution with lower peak memory. Every worker performs the complete original-minor, source, character and exact-tail checks. Its independent fixed-order determinant checker uses at most three OpenMP threads for trailing-row updates, so the default permits at most six such computation threads. The largest permitted dense array is just under 2 GiB per worker, with additional memory needed for sparse rows and input data; use `--jobs 1` when memory is limited. The earlier entrypoints remain available as frozen research history.

The expected recheck has status `PASS`, 68 required and 68 verified obligations, empty `unresolved` and `rejected` lists, and `SL8_equality_proved: true`. The finite-field determinant checks prove characteristic-zero rank lower bounds for explicit original integer minors.

The package includes the final original integer matrices and minor witnesses, packed or explicit basis data, the lower-size proof inputs, the source code, and independent audits. Temporary submatrices used only to search for a witness are reproducible intermediates; they are not needed to reverify the saved original minors. The working journal preserves the progression from partial attempts to completion.

Earlier programs and draft notes are retained as research history. The final SL8 report and the passing aggregate certificate govern the completed result. Entry points `verify_sl6_flag_induction.py` and `verify_sl7_flag_induction.py` separately recheck the lower-size proofs. Run each in its own fresh extraction: they regenerate lower certificate files that the SL8 verifier authenticates by hash.
