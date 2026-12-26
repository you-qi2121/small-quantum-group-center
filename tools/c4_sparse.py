"""Replay large C4 vanishing checks using the same BGG basis and PBW operators.

The helper uses checked signed integers for the action, then proves
vanishing by attaining the rational upper bound modulo 65521.
"""
import os
from functools import lru_cache
from pathlib import Path
import shutil
import struct
import subprocess
import tempfile
import c4_coefficients as b
import c4_filtered
from b4_filtered import factor


@lru_cache(None)
def helper():
    """Compile once per worker. Without a compiler use the rational replay."""
    if os.environ.get('C4_RATIONAL') == '1':
        return None
    folder = tempfile.TemporaryDirectory()
    work = Path(folder.name)
    src = Path(__file__).with_suffix('.cs')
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


# Symmetric exponents occupy four bits each, so no carries for col <=8.
# Bits 0:16 and 16:32 are the horizontal and vertical exterior factors.
def sym(i):
    return 1<<(32+4*i)

def pack(t):
    s,h,v=t
    return sum(1<<i for i in h)+sum(1<<(i+16) for i in v)+sum(sym(i) for i in s)

def rules(d):
    exterior=[[] for _ in range(32)]
    symmetric=[[] for _ in range(32)]
    for f in range(16,32):
        for i in range(16):
            for j,c in d.sym_action(f,i):
                symmetric[f].append((32+4*i, sym(j)-sym(i), c))
        for i in range(32):
            for j,c in d.lie(f,i):
                src=1<<i
                if i<16<=j:
                    for k,u,x in d.phi(j):
                        dest=1<<(16+k)
                        parity=(0x10000-(src<<1))+(0x100000000-(dest<<1))
                        exterior[f].append((src|dest, src, parity, dest-src+sym(u), -c*x))
                else:
                    assert i//16==j//16
                    dest=1<<j
                    parity=max(src,dest)-2*min(src,dest)
                    exterior[f].append((src|dest,src,parity,dest-src,c))
    return exterior,symmetric


def writer(eng, d, command):
    ext,sym=rules(d)
    closed={name:c.cell_contents for name,c in zip(eng.columns.__code__.co_freevars,eng.columns.__closure__)}
    parents=closed['parents'];signs=closed['signs']
    mask=2**64-1
    length=struct.Struct('<I')
    def columns(source,target,weight):
        with tempfile.TemporaryDirectory() as folder:
            arg=Path(folder)/'input.dat'
            with arg.open('wb') as out:
                def put(fmt,*args):
                    out.write(struct.pack('<'+fmt,*args))
                for f in range(16,32):
                    put('I',len(ext[f]))
                    for bits,on,par,diff,c in ext[f]:
                        lo=(diff+(1<<31))%(1<<32)-(1<<31)
                        hi=(diff-lo)>>32
                        put('IIIIQq',bits,on,par,lo & 0xffffffff,hi&mask,c)
                    put('I',len(sym[f]))
                    for shift,diff,c in sym[f]:
                        put('IQq',shift-32,(diff>>32)&mask,c)
                def node(op):
                    side,parts,c=op
                    put('iqi',-1 if side is None else side,c,len(parts))
                    if side is None:
                        for f in parts:put('I',f)
                    else:
                        for f,x in parts:
                            put('I',f)
                            node(x)
                def basis(ts):
                    put('I',len(ts))
                    out.write(b''.join(t.to_bytes(12,'little') for t in ts))
                put('I',len(target))
                index={v:i for i,v in enumerate(target)}
                for vs in target.values():basis(vs)
                put('I',len(source))
                for u,ts in source.items():
                    edges=[v for v in target if u in parents[v]]
                    put('I',len(edges))
                    for v in edges:
                        put('Iq',index[v],signs[u,v])
                        node(factor(eng.operator(u,v,weight))[1])
                    basis(ts)
            with subprocess.Popen(command+[str(arg)],stdout=subprocess.PIPE,bufsize=1<<18) as p:
                for _ in range(sum(map(len,source.values()))):
                    line=p.stdout.read(4)
                    if len(line)!=4:raise ValueError('truncated output')
                    n,=length.unpack(line)
                    raw=p.stdout.read(n)
                    assert len(raw)==n
                    assert n % 12 == 0
                    yield line + raw
                assert not p.stdout.read(1)
                assert p.wait()==0
    return columns


def certify(engine, module, row, col, weight, ch):
    backend = helper()
    if backend is None:
        return c4_filtered.certify(engine, module, row, col, weight, ch)
    assert col <= 8 and row + col <= 16
    degree = row-col
    dims = b.chain_dimensions(ch, row, col, weight)
    chain = [0]*degree
    for x, m in ch.items():
        mu, i = b.dominant(x)
        if mu == weight and i < degree:
            chain[i] += m
    left = 0
    for n in chain:
        left = n-left
        assert left >= 0
    assert left <= dims[1]
    spaces = []
    for j, size in enumerate(dims):
        block = engine.blocks(row, col, weight, degree-1+j, ch)
        assert sum(map(len, block.values())) == size
        if j == 1:
            tags, = c4_filtered.filtration([block], engine.dot, weight, False)
            grades = [256*a+16*b0+c for a, b0, c in tags]
        for key, terms in block.items():
            block[key] = list(map(pack, terms))
        spaces.append(block)
    command = backend[1]
    columns = writer(engine, module, command)
    with tempfile.TemporaryDirectory() as tmp:
        raw = Path(tmp)/'matrices.bin'
        with raw.open('wb') as f:
            f.write(struct.pack('<4i', *dims, left))
            f.write(struct.pack(f'<{len(grades)}i', *grades))
            for src, dst in zip(spaces, spaces[1:]):
                for column in columns(src, dst, weight):
                    f.write(column)
        # The process succeeds only for full rank on the retained columns.
        result = subprocess.run(command+[str(raw), '10', '-10'], check=True,
                                stdout=subprocess.PIPE, text=True)
        answer = result.stdout.splitlines()[-1].split()
        assert answer[1:5] == ['rank', str(dims[1]-left), 'gap', '0']
    return dict(weight=list(weight), dimension=b.dimension(weight),
                chain_dimensions=dims, ranks=[left, dims[1]-left],
                multiplicity=0, matrix_sha256=None)
