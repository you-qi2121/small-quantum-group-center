#!/usr/bin/env python3
"""Build the complete, hash-manifested flag-induction research package."""
import ast
import hashlib
import json
from pathlib import Path
import zipfile

ROOT=Path(__file__).resolve().parent
ARCHIVE='typeA_flag_induction_verified_2026-12-13.zip'
MANIFEST='MANIFEST_FLAG_INDUCTION.json'

def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()

def main():
    files={p for p in ROOT.iterdir() if p.is_file() and 'flag' in p.name.lower()
           and p.suffix not in {'.zip','.sha256'} and p.name!=MANIFEST
           and not p.name.endswith('_probe.json')}
    for name in ['WORKING_JOURNAL.md','manuscript_extracted.txt',
        'Invariant_center_of_type_A_small_quantum_groups.pdf',
        'typeA_bgg_maps.py','typeA_bgg_certificate.py','typeA_shapovalov.py',
        'audit_bgg_maps.py','typeA_bgg_general_cache.py','typeA_bgg_block_cache.py',
        'typeA_normal_form.py','typeA_streaming_normal_form.py',
        'typeA_support_audit.py','verify_sl6_adjoint_b2.py','MONIC_BGG_NORMALIZATION.md']:
        files.add(ROOT/name)
    files.update((ROOT/'audit_bgg_block_validation').glob('A3_2theta_block.*'))
    for suffix in ['jsonl','audit.json','metadata.json','certificate.json','signs.json']:
        files.add(ROOT/('sl6_2theta_bgg_maps_full.'+suffix))
    # Include local Python import dependencies transitively.
    while True:
        extra=set()
        for path in files:
            if path.suffix!='.py':continue
            tree=ast.parse(path.read_text(),filename=str(path))
            for node in ast.walk(tree):
                modules=([node.module] if isinstance(node,ast.ImportFrom) else
                         [x.name for x in node.names] if isinstance(node,ast.Import) else [])
                for module in modules:
                    if not module:continue
                    candidate=ROOT/(module.split('.')[0]+'.py')
                    if candidate.is_file():extra.add(candidate)
        if extra<=files:break
        files|=extra
    assert all(path.is_file() for path in files)
    # The packaged aggregate certificates must still describe current bytes.
    for name in ['FLAG_INDUCTION_SL6_CERTIFICATE.json','FLAG_INDUCTION_SL7_CERTIFICATE.json',
                 'SL8_FLAG_OBSTRUCTIONS_STATUS.json','FLAG_POSITIVE_HH_CERTIFICATE.json']:
        record=json.loads((ROOT/name).read_text())
        for dependency,digest in record.get('source_sha256',{}).items():
            assert sha(ROOT/dependency)==digest,('stale certificate',name,dependency)
            assert ROOT/dependency in files,('missing dependency',name,dependency)
        if 'checker_sha256' in record:
            assert sha(ROOT/'certify_flag_positive_hh.py')==record['checker_sha256']
    manifest={'package':'Type A flag induction, verified 2026-12-13',
        'complete_center_invariance_sizes':list(range(2,8)),
        'SL8_status':{'total_obligations':68,'certified':9,'remaining':59,'full_equality_proved':False},
        'environment':{'Python':'3.12.16','NumPy':'2.3.5','SymPy':'1.14.0'},
        'files':{str(p.relative_to(ROOT)):{'size_bytes':p.stat().st_size,'sha256':sha(p)}
                 for p in sorted(files)}}
    (ROOT/MANIFEST).write_text(json.dumps(manifest,indent=2)+'\n')
    archive=ROOT/ARCHIVE
    with zipfile.ZipFile(archive,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=9) as z:
        for path in sorted(files|{ROOT/MANIFEST}):
            info=zipfile.ZipInfo('typeA_flag_induction/'+str(path.relative_to(ROOT)),
                                 date_time=(2026,12,13,0,0,0))
            info.compress_type=zipfile.ZIP_DEFLATED
            info.external_attr=0o644<<16
            z.writestr(info,path.read_bytes(),compresslevel=9)
    with zipfile.ZipFile(archive) as z:
        assert z.testzip() is None
        for name,record in manifest['files'].items():
            content=z.read('typeA_flag_induction/'+name)
            assert len(content)==record['size_bytes']
            assert hashlib.sha256(content).hexdigest()==record['sha256']
    digest=sha(archive)
    archive.with_suffix('.sha256').write_text(digest+'  '+ARCHIVE+'\n')
    print(json.dumps({'archive':str(archive),'files':len(files)+1,
        'size_bytes':archive.stat().st_size,'sha256':digest,
        'every_archived_manifest_hash_verified':True},indent=2))

if __name__=='__main__':main()
