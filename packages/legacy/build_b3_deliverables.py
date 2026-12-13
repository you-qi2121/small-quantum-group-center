#!/usr/bin/env python3
"""Assemble the report and journal entry only from an accepted complete certificate."""
import json
from pathlib import Path
import platform
import re
import numpy as np
import sympy as sp

ROOT=Path(__file__).resolve().parent
LABELS={
    'theta':r'\theta','omega2_omega4':r'\omega_2+\omega_4',
    '2omega3':r'2\omega_3','2omega1_omega4':r'2\omega_1+\omega_4',
    'omega2_2omega5':r'\omega_2+2\omega_5','2theta':r'2\theta',
}

def table(rows):
    lines=['| Type | a | dim C^i | Incoming rank over Q | Outgoing minor size | dim C^(i+1) |',
           '|---|---:|---:|---:|---:|---:|']
    for r in rows:
        assert r['rational_incoming_rank']+r['outgoing_rank_lower_bound']==r['chain_dimension']
        label='$'+LABELS[r['label']]+'$'
        lines.append(f"| {label} | {r['a']} | {r['chain_dimension']} | "
                     f"{r['rational_incoming_rank']} | {r['outgoing_rank_lower_bound']} | "
                     f"{r['outgoing_target_dimension']} |")
    return '\n'.join(lines)

def main():
    c=json.loads((ROOT/'SL6_B3_CERTIFICATE.json').read_text())
    assert c['status']=='PASS' and c['entire_b3_column_proved_G_trivial']
    assert c['number_of_direct_calculations_checked']==42
    assert c['number_of_resolved_candidates']==c['number_of_nontrivial_support_candidates']==50
    assert not c['unresolved_candidates'] and not c['rejected_inputs']
    assert len(c['symmetry_propagated_vanishings'])==8
    rows=c['direct_calculations']
    minors=[m for r in rows for m in r['minor_certificates']]
    minor_summary=(f"The independent checker accepted {len(minors)} minor records, "
                   f"including {sum(m['rank_lower_bound']>0 for m in minors)} positive-size "
                   f"minors and all 42 outgoing witnesses, in {c['seconds']} seconds. "
                   "It resolved 50/50 support slots, with zero rejected inputs.")
    versions=f"Python {platform.python_version()}, NumPy {np.__version__}, SymPy {sp.__version__}"

    headline=r"""# Type A center: the complete SL6 b=3 column

Date: 2026-12-13.

## Main result and scope

The complete b=3 column is G-trivial for SL6:

\[
z_0^{a,3}=(z_0^{a,3})^{SL_6}\qquad(3\le a\le15).
\]

Here i=a-b, j=a+b, k=-2a, and
z_0^(a,b)=H^(a-b)(G/B,E_(a+b)^(-2a)).
This is a computer-assisted characteristic-zero result about every nontrivial
G-type. It includes the diagonal and both Lefschetz halves and does not rely
on a separate diagonal-vanishing theorem.

There are 50 nontrivial highest-weight/bidegree support slots. All 42 independent
outgoing matrices attain their required rank modulo 1,000,003. Diagram symmetry
supplies the other eight vanishings. For a=13,14,15, exact support excludes
every nontrivial type before a differential is needed.

Together with the completed b=2 calculation, the uniform b=1 theorem and
the usual b=0 flag-cohomology column, this proves G-triviality for all b<=3
in SL6. Full z_0=z_0^G remains unresolved here for SL6, SL7 and SL8.
No S2 or normality theorem is claimed.

## Exhaustive family list

| Highest weight | Supported a | Independent matrices | Result |
|---|---|---:|---|
| theta | 3 through 12 | 10 | All multiplicities zero |
| omega2+omega4 | 3 through 12 | 10 | All multiplicities zero |
| 2omega3 | 3 through 11 | 9 | All multiplicities zero |
| 2omega1+omega4 | 3 through 10 | 8 | All multiplicities zero |
| omega2+2omega5 | 3 through 10 | 0; eight by diagram symmetry | All multiplicities zero |
| 2theta | 3 through 7 | 5 | All multiplicities zero |

## Complete rank table

In every row i=a-3. The incoming rank is forced over Q by negative-Hochschild
vanishing. The outgoing column is the size of an independently verified
nonsingular minor modulo 1,000,003. Their sum is the middle dimension.
"""
    precision=r"""
## Interpretation and provenance

The largest rectangular matrix is 26,712 by 7,165, the adjoint outgoing map
at a=6. Its forced incoming rank is 1,072 and its outgoing minor has size 6,093.
The computation uses exact integer arithmetic modulo a prime; no
floating-point rank or tolerance is involved.

Every final case is bound to a complete rational BGG resolution. All five
full caches have 3,708 cover maps and 9,234 diamonds. The prior adjoint audit
expands the products. The four new full caches use the exact
Verma-Hom/leading-term method described below, after checking every edge
as a homogeneous nonzero singular vector with canonical PBW words.
All coefficients are integral and the signs anticommute.

Three early omega2+omega4 records retain partial-cache provenance. The
aggregate checker compares all 2,910 historical operators exactly to the
fully audited 3,708-map cache. The original matrix records remain unchanged.
Thus no final conclusion depends on a merely partial normalization.

The aggregate checker recomputes selected-minor determinants with a separate
elimination routine, checks exact matrix/source/cache hashes, compares chain
dimensions to exhaustive support, and records unresolved or rejected cases.
It does not rerank every large rectangular matrix. Optional stored modular
composition checks are diagnostics; the rational square audits establish
the complex identity used in the proof.

## Proof framework

The following framework was written before the last rank finished. Its
rank hypotheses are now satisfied by SL6_B3_CERTIFICATE.json in all 42
independent cases. It separates established geometric input from the new
support proof and exact calculations.
"""
    next_steps=r"""
## Position of the remaining problem

The G-equivariant symplectic sl2 action gives
(a,b) -> (15-b,15-a) in SL6. Thus the completed b<=3 region also covers
a>=12. The remaining checklist from these certificates in a+b<=15 has
20 bidegrees:

| b | a | Count |
|---:|---|---:|
| 4 | 4 through 11 | 8 |
| 5 | 5 through 10 | 6 |
| 6 | 6 through 9 | 4 |
| 7 | 7 through 8 | 2 |

This count uses no separate diagonal theorem. These entries have not been
certified by this package. The symplectic reflection follows from
Lachowska--Qi I, Theorem 4.3 and Corollary 4.4:
https://arxiv.org/html/1604.07380v3

An exact SL6 b=4 support shortlist is already complete for a=4,...,11.
There are 13 possible nonzero types, or nine families under diagram symmetry.
Four families are new relative to b=3:

- 3omega2 and 3omega4, for a=4,...,9.
- 3omega1+omega3 and omega3+3omega5, for a=4,...,7.
- omega1+omega2+omega3 and omega3+omega4+omega5, for a=4,...,10.
- omega1+omega2+omega4+omega5, only at a=4.

Small future targets include 3omega2 at (9,4), with local chain dimensions
(0,1,15), and the final self-dual type at (4,4), with dimensions (0,1,22).
Each asks for nonvanishing of one outgoing column. This is a support
shortlist: no b=4 differential or cohomology is certified in this package.

The uniform b=3 support theorem applies in SL7 and SL8 as well. We have not
computed a complete new differential column in either rank here.
The geometric obstruction remains the missing pushforward-structure-sheaf
equality discussed earlier in the journal; a resolution with normal source
alone does not prove normality of its target.

## Reproduction

From the unpacked typeA_z0_project folder:

~~~bash
python reproduce_sl6_b3.py --certificates-only
python reproduce_sl6_b3.py
python reproduce_sl6_b3.py --rebuild-maps
~~~

The first command checks supplied evidence. The second reconstructs all 42
outgoing matrices after auditing the supplied rational operators. The third
also rebuilds the operators into fresh named caches. The historical b=2
cache and manifest are preserved.

Allow several GiB of free memory for the largest matrix. Cases run
sequentially. The compressed matrix files are much smaller than their
in-memory arrays. No network or SageMath is required.

README_B3.md is the package index. MANIFEST_B3.json records the hash of
every packaged file except itself. The older MANIFEST.json binds historical
adjoint evidence and is retained separately.
"""
    framework=(ROOT/'BGG_B3_PROOF_FRAMEWORK.md').read_text()
    # Keep a connected report, while preserving the original standalone note.
    framework='\n'.join('##'+line if line.startswith('# ') else
                        '#'+line if line.startswith('## ') else line
                        for line in framework.splitlines())
    report=(headline.strip()+'\n\n'+table(rows)+'\n\n'+minor_summary+'\n\n'
            +precision.strip()+'\n\n'+framework+'\n\n'+next_steps.strip()
            +'\n\nRuntime: '+versions+'.\n')
    (ROOT/'TYPE_A_B3_PROGRESS_2026-12-13.md').write_text(report)

    readme=r"""# Completed SL6 b=3 certificates

The entire b=3 column, a=3,...,15, is G-trivial by 42 independent exact
BGG matrix calculations plus eight diagram-dual cases. This package does
not claim full z_0=z_0^G for SL6, SL7 or SL8.

## Start here

- TYPE_A_B3_PROGRESS_2026-12-13.md: result, complete rank table, proof and scope.
- SL6_B3_CERTIFICATE.txt: readable aggregate result.
- SL6_B3_CERTIFICATE.json: selected minor rows/columns, determinants,
  source hashes, rational operator provenance and exact coverage.
- WORKING_JOURNAL.md: continuing research record and earlier corrections.
- MANIFEST_B3.json: hashes for the current package.

## Run

Requirements: Python 3.10+, NumPy, SymPy. No network or SageMath is needed.
Run from the extracted typeA_z0_project folder:

~~~bash
python reproduce_sl6_b3.py --certificates-only
python reproduce_sl6_b3.py
python reproduce_sl6_b3.py --rebuild-maps
~~~

The first checks the supplied minors and provenance, the second rebuilds
matrices, and the third also rebuilds rational maps. The largest matrix
has 26,712 rows and 7,165 columns; allow several GiB of free memory.

For one case:

~~~bash
python verify_typeA_center_bgg.py --a 12 --b 3 --label theta --outgoing-only
python verify_typeA_center_bgg.py --a 11 --b 3 --label 2omega3 \
  --cache sl6_2omega3_bgg_maps_full.jsonl --outgoing-only
~~~

## Mathematical and code components

- MODULE_NORMAL_FORM.md / typeA_normal_form.py: free integral module and
  actual mixed B-action.
- UNIFORM_B3_SUPPORT_LEMMA.md: uniform six-type support theorem.
- BGG_STRUCTURAL_SHORTCUTS.md: negative-HH exactness and diagram symmetry.
- BGG_B3_PROOF_FRAMEWORK.md: assembly of the proof.
- VERMA_LEADING_DIAMOND_AUDIT.md: independent exact operator-audit review.
- typeA_bgg_general_cache.py: rational maps and exact singular-vector/
  Verma-Hom/leading-term diamond certificates.
- verify_typeA_center_bgg.py: genuine BGG matrices and modular minors.
- certify_sl6_b3.py: independent minor and provenance checker.

All four new full nonadjoint caches contain 3,708 edges and 9,234 checked
diamonds, with integral coefficients. The early partial omega2+omega4
records are explicitly matched to a full audited cache. The old
MANIFEST.json and SL6_B2_CERTIFICATE.json bind the historical adjoint audit;
they differ from the current MANIFEST_B3.json.

SL6_B4_EXPLORATORY_SHORTLIST.md and associated code/data describe support
only. They make no b=4 cohomology claim.
"""
    (ROOT/'README_B3.md').write_text(readme.strip()+'\n')

    journal_path=ROOT/'WORKING_JOURNAL.md'
    journal=journal_path.read_text()
    status=("## Current status — updated 2026-12-13\n\n"
        "Uniformly in type A, b=1 is G-trivial, b=2 has only the adjoint as a "
        "possible nontrivial type, and b=3 has the six-type support bound proved "
        "in UNIFORM_B3_SUPPORT_LEMMA.md. For sl6, BOTH complete columns b=2 "
        "and b=3 are now proved G-trivial by characteristic-zero BGG rank "
        "certificates. The new b=3 certificate accepts 42 independent calculations "
        "and eight diagram-dual cases, resolving 50/50 nontrivial support slots. "
        "Full equality for sl6, sl7 and sl8 and the normality/S2 problem remain "
        "unresolved here. The latest entry records the result and exact scope.\n")
    journal,count=re.subn(
        r"## Current status — updated [^\n]+\n.*?(?=\n## Problem\n)",
        lambda _:status,journal,count=1,flags=re.S)
    assert count==1
    marker='## 2026-12-13 — Complete SL6 b=3 and uniform support'
    entry=(marker+'\n\n<!-- BEGIN SL6_B3_COMPLETE_ENTRY -->\n\n'
           +headline.split('## Main result and scope\n',1)[1].split('## Exhaustive family list')[0]
           +'\n### Adjoint rank table\n\n'
           +table([r for r in rows if r['label']=='theta'])
           +'\n\nThe complete 42-case table is in TYPE_A_B3_PROGRESS_2026-12-13.md.\n\n'
           +minor_summary+'\n\n### Proof ingredients\n\n'
           +r"""The new uniform support proof gives only 0, theta, 2theta,
2omega1+omega_(m-2), omega2+2omega_(m-1), omega2+omega_(m-2),
omega3+omega_(m-3), with coordinate patterns that fit the rank. The
subset identity bounds positive mass by 3. The mass-three blocks (3),(21),(111)
allow residual subset sizes 0,1,2. Mixed (21)/(111) pairs contradict the
exterior-cube distinctness condition, leaving only the fully split pattern.
Its center-degree terms come only from s=0,1, with I contained in A.
The written proof has independent reviews and exhaustive block checks.

Negative total Hochschild degree proves exactness below i=a-b over Q.
Consequently the rational incoming rank is the alternating sum of earlier
chain dimensions. A nonsingular outgoing minor of the complementary size
then proves characteristic-zero vanishing. Exactness is not assumed mod p.

The diagram involution preserves the full module and its gradings and
exchanges 2omega1+omega4 with omega2+2omega5 in each bidegree.
It accounts for eight further zero multiplicities.

All five required full BGG graphs have 3,708 edges and 9,234 diamonds.
The four new caches use exact edge singular-vector checks followed by
Verma-Hom uniqueness and PBW leading-term diamond certification. This is
not described as full product expansion. Canonical-word checks passed and
all coefficients are integral. The sign system anticommutes. Three historical
partial-cache cases are matched exactly to the completed full cache.

The original unrestricted product audits ran into resource limits; completed
checkpoints were retained. Bounded memoization and the exact mathematical
square certificate replaced that bottleneck. No incomplete audit supports
the final result.

New main code: typeA_bgg_general_cache.py, verify_typeA_center_bgg.py,
certify_sl6_b3.py and reproduce_sl6_b3.py. The package contains all 42
case matrices, full support, PBW caches, rational audits, proofs and hashes.
See README_B3.md for reproduction.
"""
           +'\n\nRuntime: '+versions+'.\n\n'+next_steps.split('## Reproduction')[0]
           +'\n<!-- END SL6_B3_COMPLETE_ENTRY -->\n')
    if '<!-- BEGIN SL6_B3_COMPLETE_ENTRY -->' in journal:
        start=journal.index(marker)
        end=journal.index('<!-- END SL6_B3_COMPLETE_ENTRY -->',start)+len('<!-- END SL6_B3_COMPLETE_ENTRY -->')
        journal=journal[:start]+entry.strip()+journal[end:]
    else:
        journal=journal.rstrip()+'\n\n'+entry
    journal_path.write_text(journal)
    print('Wrote report, README and journal from the accepted complete certificate.')

if __name__=='__main__':
    main()
