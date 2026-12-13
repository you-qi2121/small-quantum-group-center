from pathlib import Path
from html.parser import HTMLParser
from urllib.parse import unquote,urlsplit
import hashlib,json,sqlite3,zipfile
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
    if r['m'] and r['block']=='Principal':assert r['dimension']==(r['m']+1)**(r['m']-1)
with sqlite3.connect(ROOT/'data/centers.sqlite') as db:assert db.execute('SELECT COUNT(*) FROM centers').fetchone()[0]==len(records)
class Links(HTMLParser):
    def handle_starttag(self,tag,attrs):
        for k,v in attrs:
            if k not in ('href','src') or not v:continue
            url=urlsplit(v)
            if url.scheme or not url.path:continue
            p=ROOT/unquote(url.path)
            assert p.is_file(),str(p)
for name in ['index','type-a','singular','other-types']:Links().feed((ROOT/f'{name}.html').read_text(encoding='utf-8'))
for m in range(2,8):
    with zipfile.ZipFile(ROOT/f'downloads/sl{m}.zip') as z:
        assert z.testzip() is None
        assert f'packages/sl{m}/__main__.py' in z.namelist()
        assert 'packages/common/cli.py' in z.namelist()
inv=json.loads((ROOT/'data/code_inventory.json').read_text())
for entry in inv:
    paths=[ROOT/'packages/legacy'/entry['file'],ROOT/'archive/b2'/entry['file']]
    assert any(p.is_file() and hashlib.sha256(p.read_bytes()).hexdigest()==entry['sha256'] for p in paths),entry['file']
print(f'PASS: {len(records)} records, dimension and representation sums, SQLite, four pages, six ZIP archives, {len(inv)} original-file hashes.')
