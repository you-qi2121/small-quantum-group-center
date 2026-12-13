# Nine certified rank-six positive-Hochschild obligations

This is partial progress toward the flag-induction test for \(SL_8\).
It does not assert \(z_0=z_0^G\) in rank eight.

For \(Y_6=\mathrm{Fl}(\mathbb C^6)\), \(\lambda=2\theta=(2,0,0,0,0,-2)\),
and every \(s=5,\ldots,13\), the new exact certificates prove

\[
\operatorname{Hom}_{SL_6}\!\left(L_{2\theta}^{\vee},
      H^{s+1}(Y_6,F_{3,s})\right)=0.
\]

These are nine of the 68 exact positive-Hochschild-degree-two obligations
in `flag_induction_support_v1_checks.json`. They account for nine of the
34 rows with highest label \(2\theta\). The other 25 rows for this
label and all 34 rows for the other two labels remain outside this result.
In particular these checks alone do not prove that the entire torus
weight space \((E_6^2)_{2\theta}\) vanishes.

## Results

All ranks below were computed modulo 1009. Every displayed minor is a
minor of the **original** differential matrix, using stored original row
and column coordinates. The last column gives the incoming and outgoing
minor determinants modulo 1009; the empty minor has determinant one.

| \(s\) | \(d=s+1\) | Chain dimensions \(C^{d-1},C^d,C^{d+1}\) | Ranks | Minor determinants |
|---|---|---|---|---|
| 5 | 6 | 20, 15, 0 | 15, 0 | 735, 1 |
| 6 | 7 | 166, 73, 10 | 63, 10 | 893, 409 |
| 7 | 8 | 557, 227, 32 | 195, 32 | 591, 893 |
| 8 | 9 | 1251, 450, 66 | 389, 61 | 589, 49 |
| 9 | 10 | 2052, 677, 108 | 575, 102 | 588, 167 |
| 10 | 11 | 2609, 778, 104 | 679, 99 | 287, 432 |
| 11 | 12 | 2539, 652, 82 | 574, 78 | 287, 896 |
| 12 | 13 | 1897, 444, 56 | 392, 52 | 1005, 609 |
| 13 | 14 | 1113, 232, 25 | 207, 25 | 583, 14 |

The two ranks sum to the middle dimension in every row. The actual
integer matrices compose to zero, so these modular lower bounds force
vanishing over \(\mathbb Q\). Several outgoing maps are not surjective;
the certificate uses their actual ranks and the actual incoming ranks.
It does not import any exactness claim for negative Hochschild degrees.

## Model and certification

The coefficient module is implemented directly using the positive-root
chart and its Hessian in `flag_audit_positive_F.py`; the existing normal
form implementation is not imported. The operator cache is the fully
audited `sl6_2theta_bgg_maps_full.jsonl`, with 3,708 exact singular maps and
9,234 exact diamonds. Its rational authenticity audit and SHA256 are
checked before use. The negative-transpose convention is independently
tested in `flag_audit_non_simple_twist.py` and explained in
`flag_audit_section5.md`.

`flag_audit_positive_F_certificate.py` constructs and saves each actual
integer matrix in CSR format, with explicit coordinate bases. It selects
independent columns by sparse modular column elimination, then reloads
the original integer CSR and verifies the selected determinant with a
separate row elimination. Thus no determinant is inferred from a graph
matching or from a transformed matrix alone.

For each \(s\), the files have stem `flag_audit_sl6_2theta_r3_sS`, where
`S` is the integer value of \(s\):

- `.json`: certificate, source/cache hashes, rank data, and original minors;
- `.incoming.integer.npz` and `.outgoing.integer.npz`: exact integer CSR
  matrices with `shape`, `indptr`, `indices`, and `data` arrays;
- `.bases.json.gz`: ordered source, middle, and target coordinates, including
  the permutation convention and the alpha/beta/gamma monomial labels.

`flag_audit_sl6_r3_summary.json` binds all nine certificate hashes to the
exact 68-row support list. Its producing script
`flag_audit_summarize_n6_r3.py` rechecks source/artifact hashes and all 18
selected original determinants. It explicitly records that 59 obligations
remain and that rank-eight center invariance is not claimed.

## Reproduction and resource limits

In a fresh output directory, or after choosing a fresh `--prefix`, run:

```bash
python flag_audit_positive_F_certificate.py --n 6 \
  --highest-weight 2,0,0,0,0,-2 --label 2theta \
  --case 3,5 --case 3,6 --case 3,7 --case 3,8 --case 3,9 \
  --case 3,10 --case 3,11 --case 3,12 --case 3,13 \
  --cache sl6_2theta_bgg_maps_full.jsonl
python flag_audit_summarize_n6_r3.py
```

The default driver refuses to overwrite existing artifacts. Explicit
`--replace` permits an intentional rerun; `--dimensions-only` performs
targeted dimension screening before assembly.

The current coefficient model precomputes alpha/gamma pairs. In rank six
their number, before weight pruning, is 4,510 for \(r=3\), 34,050 for
\(r=4\), 207,006 for \(r=5\), 1,057,730 for \(r=6\), 4,680,990 for \(r=7\),
and 18,347,010 for \(r=8\). The default guard rejects the last two ranges.
No full 68-row matrix calculation has been launched.
