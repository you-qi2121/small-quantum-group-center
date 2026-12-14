from pathlib import Path
from html.parser import HTMLParser
from urllib.parse import unquote,urlsplit
import csv,hashlib,json,sqlite3,zipfile
ROOT=Path(__file__).resolve().parents[1]
records=json.loads((ROOT/'data/centers.json').read_text(encoding='utf-8'))['records']
assert len({r['id'] for r in records})==len(records)
for r in records:
    if r['table'] and r['dimension'] is not None:
        assert all(v is not None and v>=0 for row in r['table'] for v in row),r['id']
        assert sum(sum(row) for row in r['table'])==r['dimension'],r['id']
        assert sum(t['multiplicity']*t['dimension'] for t in r['representations'])==r['dimension'],r['id']
        assert 0<=r['invariant_dimension']<=r['dimension'],r['id']
    if r['status']=='Partial computation':assert r['dimension'] is None
    if r['m'] and r['block']=='Principal' and r['dimension'] is not None:assert r['dimension']==(r['m']+1)**(r['m']-1)
with sqlite3.connect(ROOT/'data/centers.sqlite') as db:
    actual=db.execute('SELECT id, lie_type, m, block, dimension, invariant_dimension, status, record_json FROM centers ORDER BY id').fetchall()
    expected=[(r['id'],r['lie_type'],r['m'],r['block'],r['dimension'],r['invariant_dimension'],r['status'],r) for r in sorted(records,key=lambda r:r['id'])]
    assert [(*row[:-1],json.loads(row[-1])) for row in actual]==expected,'SQLite differs from canonical JSON'
with (ROOT/'data/centers.csv').open(newline='',encoding='utf-8') as f:
    reader=csv.DictReader(f)
    actual=list(reader)
    expected=[{key:'' if r[key] is None else str(r[key]) for key in reader.fieldnames} for r in records]
    assert actual==expected,'CSV differs from canonical JSON'
class Links(HTMLParser):
    in_record=False
    def handle_starttag(self,tag,attrs):
        if tag=='article':self.in_record=True
        for k,v in attrs:
            if k not in ('href','src') or not v:continue
            url=urlsplit(v)
            repo='https://github.com/you-qi2121/small-quantum-group-center/'
            if self.in_record and k=='href':
                assert v.startswith(repo),f'Record link must point into the atlas repository: {v}'
            for kind in ['blob','tree']:
                prefix=repo+kind+'/main/'
                if v.startswith(prefix):
                    path=ROOT/unquote(urlsplit(v[len(prefix):]).path)
                    assert path.exists(),f'Missing repository artifact: {path}'
            if url.scheme or not url.path:continue
            p=ROOT/unquote(url.path)
            assert p.is_file(),str(p)
    def handle_endtag(self,tag):
        if tag=='article':self.in_record=False
for name in ['index','type-a','singular','other-types','references']:Links().feed((ROOT/f'{name}.html').read_text(encoding='utf-8'))
for m in range(2,9):
    with zipfile.ZipFile(ROOT/f'downloads/sl{m}.zip') as z:
        assert z.testzip() is None
        assert f'packages/sl{m}/__main__.py' in z.namelist()
        assert 'packages/common/cli.py' in z.namelist()
        for name in z.namelist():
            assert z.read(name)==(ROOT/name).read_bytes(),f'Stale ZIP member: sl{m}/{name}'
inv=json.loads((ROOT/'data/code_inventory.json').read_text())
for entry in inv:
    paths=[ROOT/'packages/legacy'/entry['file'],ROOT/'archive/b2'/entry['file']]
    assert any(p.is_file() and hashlib.sha256(p.read_bytes()).hexdigest()==entry['sha256'] for p in paths),entry['file']
flag=json.loads((ROOT/'data/flag_inventory.json').read_text())
for entry in flag['files']:
    p=ROOT/'packages/flag_induction'/entry['file']
    assert p.is_file() and hashlib.sha256(p.read_bytes()).hexdigest()==entry['sha256'],entry['file']
for m in (6,7):
    root=ROOT/'data/verification'/f'sl{m}'
    cert=json.loads((root/f'FLAG_INDUCTION_SL{m}_CERTIFICATE.json').read_text())
    assert cert['status']=='PASS'
    for name,digest in cert['source_sha256'].items():
        p=root/name if (root/name).exists() else ROOT/'packages/flag_induction'/name
        assert hashlib.sha256(p.read_bytes()).hexdigest()==digest,name
    with zipfile.ZipFile(ROOT/f'downloads/sl{m}.zip') as z:
        assert f'packages/flag_induction/verify_sl{m}_flag_induction.py' in z.namelist()
sl8=json.loads((ROOT/'data/verification/sl8/SL8_FLAG_OBSTRUCTIONS_STATUS.json').read_text())
assert sl8['status']=='PARTIAL_CERTIFICATE' and not sl8['SL8_equality_proved']
assert (sl8['total_positive_HH_multiplicity_obligations'],sl8['verified_positive_HH_multiplicity_obligations'],sl8['remaining_positive_HH_multiplicity_obligations'])==(68,9,59)
assert len(sl8['verified_cases'])==9 and len(sl8['remaining_cases'])==59
for name,digest in sl8['source_sha256'].items():
    assert hashlib.sha256((ROOT/'packages/flag_induction'/name).read_bytes()).hexdigest()==digest,name
for case in sl8['verified_cases']:
    assert hashlib.sha256((ROOT/'packages/flag_induction'/case['record_file']).read_bytes()).hexdigest()==case['record_sha256']
r=next(r for r in records if r['id']=='a7-principal')
assert r['status']=='Partial computation' and r['dimension'] is None and r['g_action']=='Unresolved'
assert r['invariant_dimension']==9**7
with zipfile.ZipFile(ROOT/'downloads/sl8.zip') as z:
    assert 'packages/flag_induction/verify_sl8_flag_obstructions.py' in z.namelist()
print(f'PASS: {len(records)} records, dimension and representation sums, SQLite, five pages, seven ZIP archives, {len(inv)} original-file hashes.')
print(f'PASS: {len(flag["files"])} flag-archive hashes and both rerun certificate bindings.')
