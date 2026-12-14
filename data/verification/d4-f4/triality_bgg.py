"""Split the D4 trivial-weight BGG differential by diagram automorphisms."""
import argparse
from functools import lru_cache
import json
from math import prod
from pathlib import Path

import numpy as np
from scipy.sparse import coo_matrix, load_npz, save_npz

from d4_weight_bgg import BGGCalculation, WeightQuotient, encode


HERE = Path(__file__).parent
CYCLE = {1: 3, 2: 2, 3: 4, 4: 1}
SWAP = {1: 3, 2: 2, 3: 1, 4: 4}


def bracket_coeff(factory, a, b, r):
    return factory.lie_algebra_basis[a].bracket(
        factory.lie_algebra_basis[b]).monomial_coefficients().get(r, 0)


def root_permutation(factory, permutation):
    alpha = factory.lattice.alpha()
    def act(root):
        return sum(int(c)*alpha[permutation[i]] for i,c in root.monomial_coefficients().items())
    sign = {}
    for roots, step in ((factory.e_roots, 1), (factory.f_roots, -1)):
        for root in sorted(roots,key=lambda r:step*sum(r.monomial_coefficients().values())):
            if step*sum(root.monomial_coefficients().values())==1:
                sign[root] = 1
                continue
            a,b,c = next((a, root-a, bracket_coeff(factory,a,root-a,root))
                         for a in (step*alpha[i] for i in permutation)
                         if root-a in sign and bracket_coeff(factory,a,root-a,root))
            sign[root] = sign[a]*sign[b]*bracket_coeff(factory,act(a),act(b),act(root))/c
            assert abs(sign[root])==1
    for r in factory.e_roots:
        assert sign[r] == sign[-r]
    return {int(factory.root_to_index[root]):(int(factory.root_to_index[act(root)]),int(s))
            for root,s in sign.items()}


def vertex_permutation(bgg, permutation):
    table = str.maketrans({str(a):str(b) for a,b in permutation.items()})
    # Translate each reduced word then reduce it to the stored representative.
    inverse = {w:s for s,w in bgg.reduced_word_dic.items()}
    image = {}
    for source in bgg.reduced_word_dic:
        word = source.translate(table)
        target = bgg.W.from_reduced_word(list(map(int,word)))
        image[source] = inverse[target]
    signs = {'':1}
    for a,b in sorted(bgg.arrows,key=lambda e:len(e[0])):
        value = signs[a]*bgg.signs[a,b]*bgg.signs[image[a],image[b]]
        assert signs.setdefault(b,value)==value
    return image,signs


def actions(calculation, quotient, step, permutation):
    bgg = calculation.bgg
    root_action = root_permutation(quotient.factory,permutation)
    vertex_action, vertex_sign = vertex_permutation(bgg,permutation)
    orbit = {s:encode(mu) for s,mu in calculation.weights.get_vertex_weights((0,)*4).items()}
    offsets = {}
    total = 0
    for s in bgg.column[step]:
        offsets[s] = total
        total += quotient.character[orbit[s]]
    image = np.empty(total,dtype=np.int32)
    sign = np.empty(total,dtype=np.int8)
    @lru_cache(30000)
    def monomial(terms,exterior):
        ids,sgns = zip(*(root_action[i] for i in terms)) if terms else ((),())
        parity = sum(a>b for i,a in enumerate(ids) for b in ids[i+1:]) if exterior else 0
        return tuple(sorted(ids)),prod(sgns)*(-1)**parity
    for s in bgg.column[step]:
        if not quotient.character[orbit[s]]:
            continue
        t = vertex_action[s]
        assert quotient.character[orbit[s]]==quotient.character[orbit[t]]
        basis,_ = quotient.basis(orbit[s])
        _,lookup = quotient.basis(orbit[t])
        for i,term in enumerate(basis,start=offsets[s]):
            sym,a = monomial(term[0],False)
            hor,b = monomial(term[1],True)
            vert,c = monomial(term[2],True)
            image[i] = offsets[t]+lookup[sym,hor,vert]
            sign[i] = vertex_sign[s]*a*b*c
    assert np.array_equal(np.sort(image),np.arange(total))
    return image,sign


def verify_equivariance(matrix, source, target):
    src,ss = source
    dst,ts = target
    # Signed permutation conjugation, checked in bounded row blocks over Z.
    for start in range(0,matrix.shape[0],2048):
        rows = np.arange(start,min(start+2048,matrix.shape[0]))
        lhs = matrix[dst[rows],:][:,src].multiply(ts[rows,None]).tocsr()
        rhs = matrix[rows,:].multiply(ss[None,:]).tocsr()
        assert (lhs!=rhs).nnz==0, (matrix.shape,start)


def split_basis(action, eigenvalue, prime):
    image,sign = action
    size = len(image)
    reps = []
    row = []
    col = []
    coeff = []
    belongs = np.full(size,-1,dtype=np.int32)
    seen = np.zeros(size,dtype=bool)
    for rep in range(size):
        if seen[rep]:
            continue
        orbit = []
        i = rep
        value = 1
        while not seen[i]:
            seen[i] = True
            orbit.append((i,value))
            value = value*int(sign[i])*pow(eigenvalue,-1,prime)%prime
            i = image[i]
        assert i == rep
        if value != 1:
            continue
        column = len(reps)
        reps.append(rep)
        for j,c in orbit:
            belongs[j]=column
            row.append(j)
            col.append(column)
            coeff.append(c if c<=prime//2 else c-prime)
    return np.array(reps,dtype=np.int32),belongs,coo_matrix(
        (coeff,(row,col)),shape=(size,len(reps)),dtype=np.int64).tocsr()


def involution_on_fixed(involution, basis):
    image,sign = involution
    reps, belongs, embedding = basis
    mapped = image[reps]
    target = belongs[mapped]
    assert min(target,default=0)>=0
    values = np.asarray(embedding[mapped,target]).ravel()*sign[reps]
    assert (np.abs(values)==1).all()
    return target,values


def restrict(mat, source, target, prime):
    # The eigenvectors are normalized to 1 on their representative.
    answer = (mat[target[0],:] @ source[2]).tocsr()
    answer.data %= prime
    answer.eliminate_zeros()
    return answer


def gauge_actions(calculation, quotient, steps, differentials):
    bgg=calculation.bgg
    orbit={s:encode(mu) for s,mu in calculation.weights.get_vertex_weights((0,)*4).items()}
    ids = {}
    owners = []
    for step in steps:
        active = [s for s in bgg.column[step] if quotient.character[orbit[s]]]
        for s in active:
            ids[s] = len(ids)
        owners.append(np.repeat([ids[s] for s in active],
                                [quotient.character[orbit[s]] for s in active]))
    maps = [vertex_permutation(bgg,g)[0] for g in (CYCLE,SWAP)]
    bsize=len(ids)
    def bit(generator,vertex):
        return 1<<(bsize*generator+ids[vertex])
    equations={}
    def add(mask,value):
        while mask:
            lead=mask.bit_length()-1
            if lead not in equations:
                equations[lead]=(mask,value)
                return
            a,b=equations[lead]
            mask^=a
            value^=b
        assert value==0
    for vertex in ids:
        cyc,swap=maps
        gv,hv=cyc[vertex],swap[vertex]
        ggv=cyc[gv]
        add(bit(0,vertex)^bit(0,gv)^bit(0,ggv),0)
        add(bit(1,vertex)^bit(1,hv),0)
        add(bit(1,vertex)^bit(0,hv)^bit(1,cyc[hv])^bit(0,vertex)^bit(0,gv),0)
    generators = [[actions(calculation,quotient,d,g) for g in (CYCLE,SWAP)] for d in steps]
    for layer,mat in enumerate(differentials):
        # One entry per nonzero BGG block determines a candidate gauge.
        # The resulting action is then checked on every entry over Z.
        src_ids,dst_ids=owners[layer:layer+2]
        starts=np.r_[0,np.flatnonzero(np.diff(dst_ids))+1,len(dst_ids)]
        for begin,end in zip(starts[:-1],starts[1:]):
            coo=mat[begin:end,:].tocoo()
            if not coo.nnz:
                continue
            _,indices=np.unique(src_ids[coo.col],return_index=True)
            for pos in indices:
                i,j=begin+coo.row[pos],coo.col[pos]
                for g in (0,1):
                    src,ss=generators[layer][g]
                    dst,ts=generators[layer+1][g]
                    before=int(coo.data[pos])*int(ss[j])
                    after=int(mat[dst[i],src[j]])*int(ts[i])
                    assert before==after or before==-after
                    add((1<<(bsize*g+src_ids[j].item()))^(1<<(bsize*g+dst_ids[i].item())),
                        int(before!=after))
    solution=0
    for _,(mask,value) in sorted(equations.items()):
        if (mask&solution).bit_count()%2!=value:
            solution |= 1<<(mask.bit_length()-1)
    for owner,step_actions in zip(owners,generators):
        for g,(image,sign) in enumerate(step_actions):
            selected=np.fromiter((bool(solution&(1<<(bsize*g+j))) for j in range(bsize)),
                                 dtype=bool,count=bsize)
            sign[selected[owner]] *= -1
    return generators


def run(calculation,row,column,prime):
    i,j,k = row-column,row+column,-2*row
    q = WeightQuotient(calculation.bgg,j,k)
    q.basis = lru_cache(4)(q.basis.__wrapped__)
    incoming = load_npz(HERE/f'd4-{row}{column}-incoming.npz')
    outgoing = load_npz(HERE/f'd4-{row}{column}-outgoing.npz')
    actions_by_step = gauge_actions(calculation,q,range(i-1,i+2),(incoming,outgoing))
    del q
    for a,b in actions_by_step:
        x,s = a
        y,t = b
        assert np.array_equal(x[x[x]],np.arange(len(x))) and np.all(s*s[x]*s[x[x]]==1)
        assert np.array_equal(y[y],np.arange(len(y))) and np.all(t*t[y]==1)
        assert np.array_equal(y[x[y]],x[x]) and np.array_equal(t*s[y]*t[x[y]],s*s[x])
    for n in range(2):
        verify_equivariance(incoming,actions_by_step[0][n],actions_by_step[1][n])
        verify_equivariance(outgoing,actions_by_step[1][n],actions_by_step[2][n])
    print('EQUIVARIANCE',row,column,flush=True)
    cube = next(z for z in range(2,prime) if pow(z,3,prime)==1)
    fixed=[split_basis(a,1,prime) for a,b in actions_by_step]
    standard=[split_basis(a,cube,prime) for a,b in actions_by_step]
    opposite=[split_basis(a,pow(cube,-1,prime),prime) for a,b in actions_by_step]
    assert [len(x[0]) for x in standard]==[len(x[0]) for x in opposite]
    sectors = [('standard',2,standard,incoming,outgoing)]
    involutions=[involution_on_fixed(b,f) for (_,b),f in zip(actions_by_step,fixed)]
    fixed_in=restrict(incoming,fixed[0],fixed[1],prime)
    fixed_out=restrict(outgoing,fixed[1],fixed[2],prime)
    for name,value in [('trivial',1),('sign',-1)]:
        basis=[split_basis(a,value,prime) for a in involutions]
        sectors.append((name,1,basis,fixed_in,fixed_out))
    degrees=np.zeros(3,dtype=np.int64)
    stats = []
    for name,mult,b,inmat,outmat in sectors:
        sizes=[len(v[0]) for v in b]
        degrees+=mult*np.array(sizes)
        x=restrict(inmat,b[0],b[1],prime)
        y=restrict(outmat,b[1],b[2],prime)
        print(name, "MULT",mult,"CHAINS",sizes,"MATRICES",x.shape,x.nnz,y.shape,y.nnz,flush=True)
        save_npz(HERE/f'd4-{row}{column}-{prime}-{name}-in.npz',x)
        save_npz(HERE/f'd4-{row}{column}-{prime}-{name}-out.npz',y)
        stats.append(dict(sector=name,mult=mult,chains=sizes))
    assert degrees.tolist()==[incoming.shape[1],incoming.shape[0],outgoing.shape[0]]
    (HERE/f'd4-{row}{column}-{prime}-sectors.json').write_text(json.dumps(stats,indent=2)+'\n')


def main():
    p=argparse.ArgumentParser()
    p.add_argument('cells',nargs='+')
    p.add_argument('--prime',type=int,default=127)
    args=p.parse_args()
    calculation=BGGCalculation()
    for cell in args.cells:
        run(calculation,*map(int,cell.split(',')),args.prime)


if __name__=='__main__':
    main()
