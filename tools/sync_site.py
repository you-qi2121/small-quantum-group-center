"""Build, validate, and stage one consistent research snapshot for publication."""
from pathlib import Path
import argparse
import hashlib
import json
import os
import shutil
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[1]

def run(*args):
    subprocess.run([sys.executable, *args], cwd=ROOT, check=True)

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--check-certificates', action='store_true',
                        help='Rerun sl6 b=2 and the sl6/sl7 flag-induction certificates.')
    args = parser.parse_args()
    if args.check_certificates:
        with tempfile.TemporaryDirectory(prefix='atlas-verification-') as tmp:
            run('-m', 'packages.sl6', 'run', '--script', 'certify_sl6_b2.py',
                '--output', str(Path(tmp) / 'sl6-b2'))
            for m in (6,7):
                output=Path(tmp)/f'sl{m}-flag'
                run('-m', f'packages.sl{m}', 'verify-flag', '--output', str(output))
                target=ROOT/'data/verification'/f'sl{m}'
                target.mkdir(parents=True,exist_ok=True)
                subsidiary='FLAG_SL6_BGG_INPUTS' if m==6 else 'FLAG_POSITIVE_HH_CERTIFICATE'
                for stem in [f'FLAG_INDUCTION_SL{m}_CERTIFICATE',subsidiary]:
                    for suffix in ('.json','.txt'):
                        shutil.copy2(output/(stem+suffix),target/(stem+suffix))
            output=Path(tmp)/'sl8-obstructions'
            run('-m', 'packages.sl8', 'verify-obstructions', '--output', str(output))
            target=ROOT/'data/verification/sl8'
            target.mkdir(parents=True,exist_ok=True)
            for suffix in ('.json','.txt'):
                shutil.copy2(output/('SL8_FLAG_OBSTRUCTIONS_STATUS'+suffix),target/('SL8_FLAG_OBSTRUCTIONS_STATUS'+suffix))
    run('tools/build_exports.py')
    run('tools/build_site.py')
    run('tools/build_downloads.py')
    run('tools/validate.py')
    # Stage only intentional public files. Temporary verifier outputs stay outside it.
    stage = ROOT / '_site'
    if stage.exists():
        raise SystemExit('_site already exists. Choose a clean checkout for a new staged build.')
    stage.mkdir()
    for name in ['index.html', 'type-a.html', 'singular.html', 'other-types.html', 'references.html',
                 '.nojekyll', 'README.md', 'PROVENANCE.md', 'VALIDATION.md', 'requirements.txt']:
        shutil.copy2(ROOT / name, stage / name)
    for name in ['assets', 'data', 'downloads']:
        shutil.copytree(ROOT / name, stage / name)
    sha = os.environ.get('GITHUB_SHA') or subprocess.check_output(
        ['git', 'rev-parse', 'HEAD'], cwd=ROOT, text=True).strip()
    report = {
        'source_commit': sha,
        'catalog_sha256': hashlib.sha256((ROOT / 'data/centers.json').read_bytes()).hexdigest(),
        'consistency_checks': 'passed',
        'sl6_b2_stored_witness_check': 'passed' if args.check_certificates else 'not run',
        'sl6_flag_induction': 'passed' if args.check_certificates else 'not run',
        'sl7_flag_induction': 'passed' if args.check_certificates else 'not run',
        'sl8_partial_obstructions': '9 of 68 verified; 59 remain' if args.check_certificates else 'not run',
        'scope': 'SL8 partial certificate checks exact integer compositions and minors modulo 1009 for 9 of 68 obligations; it does not establish SL8 G-invariance. SL6/SL7 original matrix minors, stored compositions, source/cache hashes and exhaustive flag support regenerated. Rational PBW audits are read from saved reports, not reconstructed in this workflow. G-invariance uses the stated flag-projection, duality and Hochschild comparison premises; total dimensions additionally use the manuscript invariant-center formula.'
    }
    (stage / 'data/build-status.json').write_text(json.dumps(report, indent=2) + '\n', encoding='utf-8')
    print('Validated publication staged in _site.')

if __name__ == '__main__':
    main()
