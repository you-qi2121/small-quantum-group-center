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
                        help='Rerun the recovered sl6 b=2 witness checker; not a full-center proof.')
    args = parser.parse_args()
    if args.check_certificates:
        with tempfile.TemporaryDirectory(prefix='atlas-verification-') as tmp:
            run('-m', 'packages.sl6', 'run', '--script', 'certify_sl6_b2.py',
                '--output', str(Path(tmp) / 'sl6-b2'))
    run('tools/build_exports.py')
    run('tools/build_site.py')
    run('tools/build_downloads.py')
    run('tools/validate.py')
    # Stage only intentional public files. Temporary verifier outputs stay outside it.
    stage = ROOT / '_site'
    if stage.exists():
        raise SystemExit('_site already exists. Choose a clean checkout for a new staged build.')
    stage.mkdir()
    for name in ['index.html', 'type-a.html', 'singular.html', 'other-types.html',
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
        'scope': 'Stored sl6 b=2 minors, compositions and support only. Rational-map audit is read from the saved report. No full-center verification is asserted.'
    }
    (stage / 'data/build-status.json').write_text(json.dumps(report, indent=2) + '\n', encoding='utf-8')
    print('Validated publication staged in _site.')

if __name__ == '__main__':
    main()
