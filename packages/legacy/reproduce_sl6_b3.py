#!/usr/bin/env python3
"""Reproduce the complete SL6 b=3 vanishing certificate.

Requirements: Python 3.10+, NumPy, SymPy. No network access is used.

  python reproduce_sl6_b3.py --certificates-only
  python reproduce_sl6_b3.py
  python reproduce_sl6_b3.py --rebuild-maps

The default reconstructs all 42 independent outgoing matrices and their
modular minors, after exact rational audits of all five BGG operator caches.
It then checks the saved minors independently and includes the eight dual
cases. The largest rectangular matrix has 26,712 rows and 7,165 columns;
allow several GiB of free memory. Cases run sequentially.

--rebuild-maps derives all maps again in fresh, specifically named caches.
The historical b=2 cache and manifest are preserved. The resulting JSON/NPZ
case files replace the same b=3 records with new provenance.
"""

import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys


FAMILIES = [
    ('theta', (1,0,0,0,0,-1), range(3,13),
     'sl6_adjoint_bgg_maps_full.jsonl'),
    ('omega2_omega4', (1,1,0,0,-1,-1), range(3,13),
     'sl6_omega2_omega4_bgg_maps_full.jsonl'),
    ('2omega3', (1,1,1,-1,-1,-1), range(3,12),
     'sl6_2omega3_bgg_maps_full.jsonl'),
    ('2omega1_omega4', (2,0,0,0,-1,-1), range(3,11),
     'sl6_2omega1_omega4_bgg_maps_full_recovered.jsonl'),
    ('2theta', (2,0,0,0,0,-2), range(3,8),
     'sl6_2theta_bgg_maps_full.jsonl'),
]


def run(arguments, log=None):
    print('Running:', ' '.join(arguments), flush=True)
    command = [sys.executable, '-u', *arguments]
    if log is None:
        subprocess.run(command, check=True)
    else:
        with open(log, 'w') as stream:
            subprocess.run(command, stdout=stream,
                           stderr=subprocess.STDOUT, check=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--certificates-only', action='store_true',
                        help='Check the supplied matrices/minors and provenance only.')
    parser.add_argument('--rebuild-maps', action='store_true',
                        help='Construct fresh rational operator caches from scratch.')
    args = parser.parse_args()
    if args.certificates_only and args.rebuild_maps:
        parser.error('--certificates-only and --rebuild-maps cannot be combined')
    os.chdir(Path(__file__).resolve().parent)
    if not args.certificates_only:
        run(['uniform_b3_block_check.py'], 'uniform_b3_block_check.txt')
        run(['sl6_b3_full_support.py'], 'sl6_b3_full_support_reproduction.log')
        run(['audit_typeA_diagram_symmetry.py'],
            'audit_typeA_diagram_symmetry.txt')
        for label, weight, cases, supplied_cache in FAMILIES:
            cache = Path(supplied_cache)
            if args.rebuild_maps:
                cache = Path(f'sl6_{label}_bgg_maps_b3_rebuilt.jsonl')
                cache.unlink(missing_ok=True)
            elif label == 'theta':
                # The legacy cache predates the generic builder's identity
                # metadata. Bind a separate copy to its prior certificate,
                # then audit that identified copy with the generic routine.
                data = cache.read_bytes()
                legacy = json.loads(Path('SL6_B2_CERTIFICATE.json').read_text())
                assert hashlib.sha256(data).hexdigest() == legacy['source_sha256'][cache.name]
                cache = Path('sl6_theta_bgg_maps_b3_reproduction.jsonl')
                cache.write_bytes(data)
                cache.with_suffix('.metadata.json').write_text(json.dumps({
                    'n': 6, 'highest_weight_e': list(weight),
                    'format': 'edge-PBW-rational-jsonl-v1'
                }, indent=2)+'\n')
            run(['typeA_bgg_general_cache.py',
                 '--highest-weight', ','.join(map(str, weight)),
                 '--minimum-target-length', '1', '--cache', str(cache),
                 '--diamond-check', 'verma-leading'],
                f'sl6_{label}_b3_operator_reproduction.log')
            audit = cache.with_suffix('.audit.json')
            for a in cases:
                stem = f'sl6_a{a}_b3_{label}_mod1000003'
                run(['verify_typeA_center_bgg.py', '--a', str(a), '--b', '3',
                     '--label', label, '--cache', str(cache),
                     '--audit', str(audit), '--outgoing-only'], stem+'.txt')
    run(['certify_sl6_b3.py'], 'SL6_B3_CERTIFICATE_reproduction.log')
    print(Path('SL6_B3_CERTIFICATE.txt').read_text())


if __name__ == '__main__':
    main()
