#!/usr/bin/env python3
"""Rebuild and independently audit the complete SL6 b=2 vanishing certificate.

Run in the unpacked project with Python, NumPy and SymPy installed:
    python reproduce_sl6_b2.py
Use --rebuild-maps to reconstruct the rational map cache from scratch.
The script does not contact a network service.
"""
import argparse
from pathlib import Path
import subprocess
import sys


def run(arguments,log=None):
    print('Running:', ' '.join(arguments),flush=True)
    if log:
        with open(log,'w') as stream:
            subprocess.run([sys.executable,'-u',*arguments],stdout=stream,
                           stderr=subprocess.STDOUT,check=True)
    else:
        subprocess.run([sys.executable,'-u',*arguments],check=True)


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--rebuild-maps',action='store_true')
    args=parser.parse_args()
    import os
    os.chdir(Path(__file__).resolve().parent)
    cache=Path('sl6_adjoint_bgg_maps_full.jsonl')
    if args.rebuild_maps or not cache.exists():
        cache.unlink(missing_ok=True)
        run(['typeA_bgg_certificate.py','--minimum-target-length','1',
             '--cache',str(cache)],'sl6_adjoint_bgg_maps_full_build.log')
    run(['audit_bgg_maps.py','--cache',str(cache),'--n','6',
         '--lambda','1,0,0,0,0,-1','--output','audit_bgg_sl6_full.json'],
        'audit_bgg_sl6_full.log')
    run(['audit_module_normal_form.py'],'audit_module_normal_form_result.txt')
    for a in range(2,12):
        run(['verify_sl6_adjoint_b2.py','--a',str(a),'--cache',str(cache)],
            f'sl6_a{a}_adjoint_b2_mod1000003.txt')
    run(['certify_sl6_b2.py'],'SL6_B2_CERTIFICATE.txt')
    print(Path('SL6_B2_CERTIFICATE.txt').read_text())


if __name__=='__main__':
    main()
