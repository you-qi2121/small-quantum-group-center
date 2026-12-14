"""Read catalog data or run recovered scripts in an isolated output directory."""
import argparse,json,pathlib,shutil,subprocess,sys
ROOT=pathlib.Path(__file__).resolve().parents[1]
def main(m):
    parser=argparse.ArgumentParser(description=f"SL{m} center data and recovered computations")
    parser.add_argument('command',choices=['data','check-table','list-code','run','verify-flag','verify-obstructions'],nargs='?',default='data')
    parser.add_argument('--script');parser.add_argument('--output',type=pathlib.Path,default=pathlib.Path(f'run-sl{m}'))
    args,extra=parser.parse_known_args()
    if args.command in ('verify-flag','verify-obstructions'):
        if args.command=='verify-flag' and m not in (6,7):parser.error('Flag-induction entry points are provided for sl6 and sl7')
        if args.command=='verify-obstructions' and m!=8:parser.error('Partial obstruction verification is provided for sl8')
        if extra or args.script:parser.error(f'{args.command} accepts only --output')
        out=args.output.resolve()
        if out.exists():parser.error('Output directory already exists; choose a new directory')
        shutil.copytree(ROOT/'flag_induction',out)
        subprocess.run([sys.executable,str(ROOT/'common/flag_runner.py'),
                        str(out/('verify_sl8_flag_obstructions.py' if m==8 else f'verify_sl{m}_flag_induction.py'))],cwd=out,check=True)
        return
    data=json.loads((ROOT.parent/'data/centers.json').read_text(encoding='utf-8'))['records']
    rows=[r for r in data if r['m']==m]
    if args.command=='data': print(json.dumps(rows,indent=2,ensure_ascii=False));return
    if args.command=='check-table':
        for r in rows:
            if r['table'] and r['dimension'] is not None:
                assert sum(sum(row) for row in r['table'])==r['dimension'],r['id']
                print(r['id'], 'table sum OK (not a BGG proof rerun)')
            else: print(r['id'],'no complete bigraded table bundled')
        return
    scripts=sorted((ROOT/'legacy').glob('*.py'))
    applicable=[p for p in scripts if f'sl{m}' in p.name or p.name=='typeA_support_audit.py' or (m==6 and p.name=='verify_typeA_center_bgg.py')]
    if args.command=='list-code':
        print('\n'.join(p.name for p in applicable));return
    selected=next((p for p in applicable if p.name==args.script),None)
    if selected is None:parser.error('Choose a script from list-code with --script NAME')
    if any(x=='--n' or x.startswith('--n=') for x in extra):parser.error('The package fixes m; choose another rank package instead of --n')
    if selected.name=='typeA_support_audit.py':extra.extend(['--n',str(m),'--output',f'sl{m}_support_audit.json'])
    out=args.output.resolve()
    if out.exists():parser.error('Output directory already exists; choose a new directory to preserve prior results')
    shutil.copytree(ROOT/'legacy',out)
    subprocess.run([sys.executable,str(out/selected.name),*extra],cwd=out,check=True)
if __name__=='__main__':raise SystemExit('Use python -m packages.sl2 ... through packages.sl8 ...')
