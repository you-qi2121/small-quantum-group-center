# sl_3 / A2

From the repository root:

```sh
python -m packages.sl3 data
python -m packages.sl3 check-table
python -m packages.sl3 list-code
```

`check-table` checks imported numerical consistency only. It is not a
recomputation of the center or a verification of G-invariance.
Recovered original Python modules and certificates are in `../legacy`.
They are shared rather than copied six times, preserving audited imports.
Use `run --script NAME --output NEW_DIRECTORY` for scripts listed by list-code.
Runs copy the original sources and data to a new output directory.
For m=2..5, historical published BGG software is linked in the source records;
the project archives do not supply a separate original full-center script for every m.
For m=6 and m=7, the recovered flag-induction archive is available in
`packages/flag_induction` and included in both rank downloads. Run
`python -m packages.sl6 verify-flag --output run-sl6-flag` or the sl7 analogue.
Both certificate verifiers passed; see the root README for verification scope
and mathematical premises. Older column and support scripts remain available.
