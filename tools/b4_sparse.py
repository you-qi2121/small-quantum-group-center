"""Prove vanishing by a maximal minor of the outgoing B4 differential."""
from pathlib import Path
import os
import shutil
from functools import lru_cache
import struct
import subprocess
import tempfile

import b4_bgg as g
from c4_sparse import helper, pack, writer


@lru_cache(None)
def rank_helper():
    """Compile once per worker. Without a compiler use the rational replay."""
    folder = tempfile.TemporaryDirectory()
    work = Path(folder.name)
    src = Path(__file__).with_name('b4_rank.cs')
    csc = Path(os.environ.get('WINDIR', 'C:/Windows')) / 'Microsoft.NET/Framework64/v4.0.30319/csc.exe'
    if os.name == 'nt' and csc.is_file():
        exe = work/'replay.exe'
        subprocess.run([str(csc), '/nologo', '/checked+', '/optimize+',
                        '/out:'+str(exe), str(src)], cwd=work, check=True)
        return folder, [str(exe)]
    sdk = shutil.which('dotnet')
    if sdk:
        versions = subprocess.check_output([sdk, '--list-sdks'], text=True).splitlines()
        major = max((int(v.split('.')[0]) for v in versions if v and v[0].isdigit()), default=0)
        if major >= 8:
            # Use the SDK's own reference assemblies, with no package sources.
            shutil.copyfile(src, work/'Replay.cs')
            (work/'NuGet.Config').write_text(
                '<configuration><packageSources><clear /></packageSources></configuration>')
            (work/'Replay.csproj').write_text(
                '<Project Sdk="Microsoft.NET.Sdk"><PropertyGroup>'
                f'<TargetFramework>net{major}.0</TargetFramework><OutputType>Exe</OutputType>'
                '<CheckForOverflowUnderflow>true</CheckForOverflowUnderflow>'
                '</PropertyGroup></Project>')
            subprocess.run([sdk, 'build', 'Replay.csproj', '-c', 'Release',
                            '--nologo', '-o', 'out'], cwd=work, check=True)
            return folder, [sdk, str(work/'out/Replay.dll')]
    folder.cleanup()
    return None


def certify(r,c,w,ch):
    backend=helper()
    assert 1<=c<=r and r+c<=16
    b=g.b
    engine=g._resolution
    dims=b.chain_dimensions(ch,r,c,w)
    degree=r-c
    counts=[0]*degree
    for x,m in ch.items():
        mu,k=b.dominant(x)
        if mu==w and k<degree:
            counts[k]+=m
    left=0
    for n in counts:
        left=n-left
        assert left>=0
    assert 0<=left<=dims[1]
    if backend is None:
        rec=g.filtered.certify(engine,g.d,r,c,w,ch,nested=True)
        assert rec['multiplicity']==0 and rec['ranks'][0]==left
        del rec['matrix_sha256']
        return rec
    layered=dims[1]>=140000
    spaces=[]
    for j,size in enumerate(dims):
        block=engine.blocks(r,c,w,degree-1+j,ch)
        assert sum(map(len,block.values()))==size
        if j==1:
            tags,=g.filtered.filtration([block],engine.dot,w,layered)
            grades=[256*t[0]+16*t[1]+t[2] for t in tags]
            if layered:
                fine=[65536*d+256*t[3]+16*t[4]+t[5] for d,t in zip(grades,tags)]
            del tags
        for key,terms in block.items():
            block[key]=list(map(pack,terms))
        spaces.append(block)
    command=backend[1]
    columns=writer(engine,g.d,command)
    with tempfile.TemporaryDirectory() as tmp:
        raw=Path(tmp)/'b4.bin'
        with raw.open('wb') as f:
            f.write(struct.pack('<4i',*dims,left))
            f.write(struct.pack(f'<{len(grades)}i',*grades))
            for src,dst in zip(spaces,spaces[1:]):
                for column in columns(src,dst,w):
                    f.write(column)
        if layered:
            Path(str(raw)+'.fine').write_bytes(struct.pack(f'<{len(fine)}i',*fine))
            args=rank_helper()[1]+[str(raw),'1' if r==10 else '10','10']
        else:
            args=command+[str(raw),'10','-10']
        result=subprocess.run(args,check=True,
                              stdout=subprocess.PIPE,text=True)
        answer=result.stdout.splitlines()[-1].split()
        assert answer[1:5]==['rank',str(dims[1]-left),'gap','0']
    return dict(weight=list(w), dimension=b.dimension(w), chain_dimensions=dims,
                ranks=[left,dims[1]-left], multiplicity=0)


def accelerated(engine):
    """Evaluate the same integral columns with the checked rank-four helper."""
    from types import SimpleNamespace
    backend=helper()
    if backend is None:
        return engine
    generate=writer(engine,g.d,backend[1])
    def columns(source,target,weight):
        def packed(block):
            return {v:list(map(pack,terms)) for v,terms in block.items()}
        for raw in generate(packed(source),packed(target),weight):
            result=dict(struct.iter_unpack('<Iq',memoryview(raw)[4:]))
            assert 12*len(result)==len(raw)-4 and all(result.values())
            yield result
    return SimpleNamespace(columns=columns,dot=engine.dot,blocks=engine.blocks)
