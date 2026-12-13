# Independent audit of the generalized center BGG driver

Date: 2026-12-13. Reviewed `verify_typeA_center_bgg.py` together with the
operator evaluator and modular elimination functions it imports from
`verify_sl6_adjoint_b2.py`.

## Conclusion

The outgoing-only characteristic-zero certificate is correct. The incoming
rank formula has the right indices and signs, and the sparse-column to dense
matrix assembly does not discard or double-count contributions. No change to
the driver or shared module code was needed.

## Mathematical and implementation checks

* The driver sets i=a-b and computes complete chain dimensions from the exact
  T-character, including degrees strictly below i. It does not use only a
  three-term window to infer the incoming rank.
* Its sum `sum((-1)**(i-1-q)*c[q] for q in range(i))` is the rank forced by
  exactness in all degrees q<i. At i=0 it correctly gives zero. This is a
  characteristic-zero theorem from negative total Hochschild degree, as proved
  in `BGG_STRUCTURAL_SHORTCUTS.md`.
* The necessary outgoing rank is dim C^i minus that forced incoming rank. A
  modular minor attaining this number proves rational vanishing. A smaller
  modular rank is not treated as evidence of a characteristic-zero class.
* For every active source and target Weyl vertex, the independently generated
  integral normal-form weight-space dimension is compared with the character
  multiplicity. Offsets are accumulated separately in each chain degree.
* Every PBW monomial is checked to have the required weight shift. Every
  rational coefficient denominator is checked to be invertible modulo p.
  The evaluator acts from the rightmost PBW factor first, and adds all PBW-term
  contributions in each sparse source column before returning that column.
* Dense assembly uses assignment rather than addition. This is correct:
  each source-target Bruhat cover contributes exactly one block, distinct
  source vertices have disjoint column intervals, and distinct target vertices
  have disjoint row intervals. All addition within an individual operator
  block has already taken place in the evaluator.
* The modular elimination routine tracks the original row labels through row
  swaps. Its selected original rows and pivot columns therefore define a
  nonzero minor. The new aggregate checker independently recomputes that
  minor's determinant; it does not merely multiply stored elimination pivots.
* Prime bounds keep modular scalar products inside signed int64. Optional
  dense composition checks have a separate bound on the full dot-product sum.

## Provenance qualification and aggregate checker

The generalized driver accepts both new rational audits with an embedded cache
hash and a legacy adjoint audit without that field. The latter is an archival
provenance weakness, not a matrix or mathematical defect. The aggregate checker
`certify_sl6_b3.py` binds the legacy audit and cache through the already retained
complete b=2 certificate and manifest. New audits are bound directly by their
embedded cache hash.

If a JSONL operator cache has subsequently been extended, the checker locates
the exact historical byte prefix using its recorded SHA-256. It then requires
every historical operator to occur unchanged in a currently audited prefix.
Consequently an updated audit can supersede an older audit without assuming
that arbitrary changed cache contents are trustworthy. A rewritten coefficient
or missing historical prefix makes the checker reject the case.

The checker also verifies the case's source hashes, matrix shapes and hashes,
selected minor determinants, character dimensions, denominator list, sign-system
statistics, and highest-weight/audit identity. It reports the current complete
set of unresolved candidates from `sl6_b3_full_support.json`, taking the proven
diagram symmetry into account.

The checker does not rerank the large rectangular matrices. It does not
recompute optional modular compositions; the proof uses the rational BGG square
audit, and this distinction is recorded explicitly in the combined certificate.
The separate module and rational-map audits remain part of the certificate's
mathematical inputs.

## Initial execution

The first completed snapshot contained eight direct b=3 calculations and passed
all checks in approximately 2.28 seconds. In particular the independent selected
minor determinants were nonzero for the adjoint cases:

| a | Outgoing minor size | Determinant modulo 1000003 |
|---:|---:|---:|
| 3 | 1531 | 766311 |
| 9 | 2014 | 911134 |
| 10 | 810 | 391254 |
| 11 | 214 | 108168 |
| 12 | 32 | 725135 |

These numbers describe that initial snapshot only. Re-running the checker
refreshes `SL6_B3_CERTIFICATE.json` and `.txt` as additional cases finish.

## Diagonal literature lookup

Lachowska--Qi II, *The center of small quantum groups II: singular blocks*,
Theorem 3.6 states that for a simple complex group and any parabolic P,

    H^0(T*(G/P), Lambda^(2r) T)^(-2r) = C tau^r.

Source: https://arxiv.org/html/1703.02457v3, Section 3.2.

This published theorem is not used in the computational certificate. The
adjoint diagonal case above was instead checked by its explicit injective
matrix. The proof of the published theorem is not audited by this driver
review; its stated general indecomposability lemma for exterior tangent powers
requires care for partial flag varieties, where such exterior powers can split.
