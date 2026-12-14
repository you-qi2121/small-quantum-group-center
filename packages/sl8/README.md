# Completed SL8 principal-block certificate

The complete aggregate certificate records PASS: 68 required and 68 verified
rank-six HH2 obligations, no unresolved or rejected cases, and
`SL8_equality_proved: true`. The final support contains only the trivial
SL8 representation. Under the stated geometric and root-of-unity hypotheses,
the center and its invariant part both have dimension 9^7 = 4,782,969.

## Publication evidence check

From the repository root, or an extracted `sl8.zip`, run:

```sh
python -m packages.sl8 verify-certificate
```

This checks the complete saved aggregate, the exact 68-case set, all case
bindings, source inventory, rank arithmetic, and the saved final support.
It does not recompute determinants or reconstruct BGG matrices. The original
completed numerical run is documented in `data/verification/sl8/SL8_FINAL_REPORT.md`.
The old nine-case obstruction certificate is retained only as historical data.

## Full numerical reproduction

`downloads/sl8-proof-source.zip` contains unchanged original source, all 68
case certificates and minor witnesses, support, lower-size certificates,
and required audit notes. Extract it to obtain `typeA_z0_sl8`.
The original matrix and basis binaries are distributed separately; their
required paths are listed in `data/verification/sl8/SOURCE_INVENTORY.json`.
Obtain the five `typeA_sl8_data_01.zip` through `typeA_sl8_data_05.zip`
archives from the [SL8 release](https://github.com/you-qi2121/small-quantum-group-center/releases/tag/sl8-complete-2026-12-13) and extract into the same parent. Archive sizes and SHA-256 hashes are in [MATRIX_ARCHIVES.json](../../data/verification/sl8/MATRIX_ARCHIVES.json).
Use a fresh extraction; lower-size verifiers regenerate hashed receipts.

On Linux with Python, NumPy, SymPy and a C++17 compiler with OpenMP:

```sh
cd typeA_z0_sl8
python -m pip install numpy sympy
OPENBLAS_NUM_THREADS=1 python verify_sl8_complete_v10.py --jobs 1 --output SL8_RECHECK.json
```

The expected result is PASS, 68 verified obligations, empty unresolved and
rejected lists, and `SL8_equality_proved: true`. This is the full numerical
checker; the fast publication evidence check above is deliberately separate.
The main manuscript PDF and working journal are not included in the public
source/evidence bundle.
