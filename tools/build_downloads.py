from pathlib import Path
import json,zipfile
ROOT=Path(__file__).resolve().parents[1]
out=ROOT/'downloads';out.mkdir(exist_ok=True)
for m in range(2,9):
    with zipfile.ZipFile(out/f'sl{m}.zip','w',zipfile.ZIP_DEFLATED,compresslevel=6) as z:
        files=[ROOT/'README.md',ROOT/'requirements.txt',ROOT/'PROVENANCE.md',ROOT/'packages/__init__.py',ROOT/'assets/papers/G_invariance_of_center.pdf',ROOT/'tools/verify_b4.py',ROOT/'tools/b4_differentials.py',ROOT/'tools/b4_bgg.py',
               ROOT/'tools/b4_exterior.py',ROOT/'tools/c4_315.py',ROOT/'tools/b4_adjoint.py',ROOT/'tools/c4_adjoint.py',
               ROOT/'tools/b4_cartan.py',ROOT/'tools/b4_factor_action.py',ROOT/'tools/b4_extension.py',ROOT/'tools/c4_cartan.py',
               ROOT/'tools/b4_sparse.py',ROOT/'tools/b4_rank.cs',ROOT/'tools/c4_sparse.py',ROOT/'tools/c4_sparse.cs',ROOT/'tools/c4_filtered.py',ROOT/'tools/c4_coefficients.py',
               ROOT/'tools/b4_filtered.py',ROOT/'tools/b4_incoming.py',ROOT/'tools/rank_four_bgg.py',ROOT/'tools/orthogonal_coefficients.py',
               ROOT/'tools/c3_singular.py',ROOT/'tools/d4_singular.py',ROOT/'tools/verify_d4_f4_edges.py']
        folders=[f'packages/sl{m}','packages/common','packages/legacy','data']
        if m in (6,7,8):folders.append('packages/flag_induction')
        for folder in folders:
            files.extend(p for p in (ROOT/folder).rglob('*') if p.is_file() and '__pycache__' not in p.parts and p.suffix!='.pyc')
        if m==8:files.append(ROOT/'downloads/sl8-proof-source.zip')
        for f in files:z.write(f,f.relative_to(ROOT))
    print('Built',f'sl{m}.zip')
