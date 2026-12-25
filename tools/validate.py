from site_pages import PAGES, NAV, record_page
from annotate_nontrivial_cells import annotations
from c3_singular import verify as verify_c3_singular
from d4_singular import verify as verify_d4_singular
from verify_b4 import verify as verify_b4
from verify_c4 import verify as verify_c4
from verify_d4_f4_edges import BGG_RECEIPT, CARTAN, RECEIPT, catalog_data, compute, verify_d4_adjoint, verify_d4_incoming_rank_profile, verify_d4_invariant_bounds, verify_d4_nontrivial_vanishing, verify_d4_weight_traces, verify_f4_weight_ranks
from pathlib import Path
from html.parser import HTMLParser
from urllib.parse import unquote,urlsplit
import csv,hashlib,json,os,sqlite3,sys,zipfile
ROOT=Path(__file__).resolve().parents[1]
records=json.loads((ROOT/'data/centers.json').read_text(encoding='utf-8'))['records']
verify_c3_singular()
verify_c4()
if os.environ.get('GITHUB_ACTIONS')=='true' and sys.platform=='linux':
    # The two families are independent. Both must pass before staging.
    from concurrent.futures import ProcessPoolExecutor
    with ProcessPoolExecutor(max_workers=2) as pool:
        pending = [pool.submit(f) for f in (verify_b4,verify_d4_singular)]
        for task in pending:
            task.result()
else:
    verify_b4()
    verify_d4_singular()
assert len({r['id'] for r in records})==len(records)
for r in records:
    if r['table'] and r['dimension'] is not None:
        assert all(v is not None and v>=0 for row in r['table'] for v in row),r['id']
        assert sum(sum(row) for row in r['table'])==r['dimension'],r['id']
        assert sum(t['multiplicity']*t['dimension'] for t in r['representations'])==r['dimension'],r['id']
        assert 0<=r['invariant_dimension']<=r['dimension'],r['id']
    if r['status']=='Partial computation':assert r['dimension'] is None
    if r['m'] and r['block']=='Principal' and r['dimension'] is not None:assert r['dimension']==(r['m']+1)**(r['m']-1)
rank_four = json.loads(RECEIPT.read_text(encoding='utf-8'))
assert rank_four == {lie_type: compute(lie_type) for lie_type in CARTAN}
bgg = json.loads(BGG_RECEIPT.read_text(encoding='utf-8'))
assert bgg.keys() == rank_four.keys()
for record in records:
    assert record.get('nontrivial_cells', []) == annotations(record, bgg), record['id']
verify_d4_adjoint(bgg["D4"])
f4_nontrivial_lower_bound = verify_f4_weight_ranks(bgg["F4"])
for lie_type, evidence in rank_four.items():
    record = next(r for r in records if r['id'] == f'{lie_type.lower()}-principal')
    table, representations = catalog_data(lie_type, evidence, bgg[lie_type])
    subtotal = sum(v for row in table for v in row if v is not None)
    assert record['table'] == table
    assert record['known_dimension_subtotal'] == subtotal
    assert record['invariant_dimension_lower_bound'] == evidence['affine_springer_invariant_lower_bound']
    if all(v is not None for row in table for v in row):
        assert record['status'] == 'Completed computation'
        assert record['dimension'] == subtotal
        assert record['invariant_dimension'] == sum(t['multiplicity'] for t in representations
                                                    if t['dimension'] == 1)
    else:
        assert record['status'] == 'Partial computation'
        assert record['dimension'] is record['invariant_dimension'] is None
    assert record['g_action'] == ('Nontrivial' if len(representations) > 1 else 'Unknown')
    assert record['representations'] == representations
    known_nontrivial = sum(rep['multiplicity'] * rep['dimension']
                           for rep in representations if rep['dimension'] > 1)
    nontrivial_lower_bound = f4_nontrivial_lower_bound if lie_type == 'F4' else known_nontrivial
    assert nontrivial_lower_bound >= known_nontrivial
    assert record['dimension_lower_bound'] == record['invariant_dimension_lower_bound'] + nontrivial_lower_bound
rank_four_invariants = json.loads(BGG_RECEIPT.with_name('bgg-invariants.json').read_text(encoding='utf-8'))
d4_table, _ = catalog_data('D4', rank_four['D4'], bgg['D4'])
verify_d4_weight_traces(bgg['D4'], rank_four_invariants['D4'], d4_table)
verify_d4_nontrivial_vanishing(d4_table)
verify_d4_incoming_rank_profile(d4_table)
verify_d4_invariant_bounds(d4_table, bgg["D4"])
for lie_type, cells in rank_four_invariants.items():
    evidence = rank_four[lie_type]
    n = evidence['positive_roots']
    table, _ = catalog_data(lie_type, evidence, bgg[lie_type])
    decompositions = {(cell['row'], cell['column']): cell['constituents'] for cell in bgg[lie_type]}
    seen = set()
    for cell in cells:
        row, column, value = cell['row'], cell['column'], cell['multiplicity']
        assert 0 < column <= row and row + column <= n and value >= 0
        assert (row, column) not in seen
        seen.add((row, column))
        if (row, column) in decompositions:
            trivial = sum(rep['multiplicity'] for rep in decompositions[row, column]
                          if rep['weight'] == [0] * 4)
            assert trivial == value
        else:
            assert table[row][column] in (None, value)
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
        if tag=='article':
            self.entries.append(dict(attrs)['id'])
        if tag=='a' and dict(attrs).get('aria-current')=='page':
            self.current.append(dict(attrs)['href'])
        if tag=='article':
            self.in_record=True
            self.record_ids=set()
            self.record_fragments=set()
        if self.in_record:
            target=dict(attrs).get('id')
            if target:
                assert target not in self.record_ids, f'Duplicate ID inside record: {target}'
                self.record_ids.add(target)
        for k,v in attrs:
            if k not in ('href','src') or not v:continue
            url=urlsplit(v)
            repo='https://github.com/you-qi2121/small-quantum-group-center/'
            if self.in_record and k=='href':
                if v.startswith('#'):
                    self.record_fragments.add(unquote(url.fragment))
                    continue
                assert v.startswith(repo),f'Record source link must point into the atlas repository: {v}'
            for kind in ['blob','tree']:
                prefix=repo+kind+'/main/'
                if v.startswith(prefix):
                    path=ROOT/unquote(urlsplit(v[len(prefix):]).path)
                    assert path.exists(),f'Missing repository artifact: {path}'
            if url.scheme or not url.path:continue
            p=ROOT/unquote(url.path)
            assert p.is_file(),str(p)
    def handle_endtag(self,tag):
        if tag=='article':
            missing=self.record_fragments-self.record_ids
            assert not missing, f'Missing fragment targets inside record: {sorted(missing)}'
            self.in_record=False
for name in PAGES:
    parser = Links()
    parser.entries, parser.current = [], []
    parser.feed((ROOT/name).read_text(encoding='utf-8'))
    assert parser.current == ([name] if name in NAV else []), name
    expected_ids = [r['id'] for r in records if record_page(r)==name]
    assert sorted(parser.entries) == sorted(expected_ids), name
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
import sys
sys.path.insert(0,str(ROOT))
from packages.sl8.verify_certificate import verify
verify()
r=next(r for r in records if r['id']=='a7-principal')
assert r['status']=='Completed certificate' and r['dimension']==r['invariant_dimension']==9**7 and r['g_action']=='Trivial'
assert '9 of 68' not in (ROOT/'type-a.html').read_text(encoding='utf-8')
with zipfile.ZipFile(ROOT/'downloads/sl8.zip') as z:
    assert 'packages/sl8/verify_certificate.py' in z.namelist()
    assert 'downloads/sl8-proof-source.zip' in z.namelist()
print(f'PASS: {len(records)} records, dimension and representation sums, SQLite, {len(NAV)} pages and legacy links, seven ZIP archives, {len(inv)} original-file hashes.')
print(f'PASS: {len(flag["files"])} flag-archive hashes and both rerun certificate bindings.')
