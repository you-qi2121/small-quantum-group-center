"""Build, validate, and stage one consistent research snapshot for publication."""
from pathlib import Path
from site_pages import PAGES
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
            run('-m', 'packages.sl8', 'verify-certificate')
    run('tools/build_exports.py')
    run('tools/build_site.py')
    run('tools/build_downloads.py')
    run('tools/validate.py')
    # Stage only intentional public files. Temporary verifier outputs stay outside it.
    stage = ROOT / '_site'
    if stage.exists():
        raise SystemExit('_site already exists. Choose a clean checkout for a new staged build.')
    stage.mkdir()
    for name in [*PAGES,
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
        'b4_initial_computation': 'passed: 153 exact cells, Cartan tables, adjoint bound and exterior powers, all incoming rank profiles checked, rational BGG replays with integral composition checks and modular rank certificates at four midpoints',
        'c4_principal': 'passed: 354 BGG weight complexes, Cartan tables, wall and Weyl sign tests, and all 153 totals under the stated comparisons.',
        'c3_singular': 'passed: all seven singular tables and independent comparison with both published C3 tables',
        'd4_singular': 'passed: all 15 standard singular subsets, triality, Hodge edges, integral compositions and rational BGG ranks',
        'd4_f4_partial_tables': 'passed: complete D4 principal and partial F4 principal tables, with Hodge, Lefschetz and BGG receipt checks. BGG differential replay is separate.',
        'sl6_b2_stored_witness_check': 'passed' if args.check_certificates else 'not run',
        'sl6_flag_induction': 'passed' if args.check_certificates else 'not run',
        'sl7_flag_induction': 'passed' if args.check_certificates else 'not run',
        'sl8_complete_certificate_evidence': 'passed: 68 of 68; numerical replay not repeated' if args.check_certificates else 'not run',
        'scope': 'SL8 complete saved certificate authenticates all 68 cases and trivial final support; publication checks hashes and rank arithmetic, not a fresh full numerical replay. SL6/SL7 original matrix minors, stored compositions, source/cache hashes and exhaustive flag support regenerated. Rational PBW audits are read from saved reports, not reconstructed in this workflow. G-invariance uses the stated flag-projection, duality and Hochschild comparison premises; total dimensions additionally use the manuscript invariant-center formula.'
    }
    (stage / 'data/build-status.json').write_text(json.dumps(report, indent=2) + '\n', encoding='utf-8')
    print('Validated publication staged in _site.')

if __name__ == '__main__':
    main()
