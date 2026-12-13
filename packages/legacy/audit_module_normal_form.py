"""Validate integral normal form against the old ambient quotient and Lie brackets.

Run: python audit_module_normal_form.py
No randomized choices are used. Output is suitable for a computation journal.
"""
from collections import defaultdict
from itertools import permutations
import json
import time
from typeA_normal_form import NormalFormE, add_weight


def invlen(p):
    return sum(p[i]>p[j] for i in range(len(p)) for j in range(i+1,len(p)))


def dot(n,p):
    lam=[1]+[0]*(n-2)+[-1]
    rho2=[n-1-2*i for i in range(n)]
    v=[2*lam[i]+rho2[i] for i in range(n)]
    out=[0]*n
    for i in range(n): out[p[i]]=v[i]
    return tuple((out[i]-rho2[i])//2 for i in range(n))


def addvec(target,source,c=1):
    for k,v in source.items(): target[k]+=c*v


def clean(v,p=None):
    return {k:(c%p if p else c) for k,c in v.items() if (c%p if p else c)}


def action_poly_basis(E,x,vec):
    out=defaultdict(int)
    for basis,c in vec.items(): addvec(out,E.action_basis(x,basis),c)
    return clean(out)


def lie_checks(E,bases):
    count=0
    for basis in bases:
        for x in E.n_roots:
            for y in E.n_roots:
                out=defaultdict(int)
                addvec(out,action_poly_basis(E,x,E.action_basis(y,basis)))
                addvec(out,action_poly_basis(E,y,E.action_basis(x,basis)),-1)
                for be,c in E.bracket(x,y):
                    assert be[0]=='n'
                    addvec(out,E.action_basis(be[1],basis),-c)
                assert not clean(out),(E.n,E.a,E.b,x,y,basis,clean(out))
                count+=1
    return count


def ambient_reduction(E,old,basis):
    _,U,G,M=basis
    return E.normal_form_ambient(U,G,M)


def compare_quotient(E,mu,oldE,old):
    oldsrc=oldE.space(mu);src=E.space(mu);p=oldE.p
    assert src.dim==oldsrc.dim,(mu,src.dim,oldsrc.dim)
    # The normal form is an integral retraction onto the pure-u g basis.
    # Verify that every exact defining relation maps to zero integrally.
    old.specs_cur_source=old.specs(E.j-1,E.k)
    ts=old.specs(E.j,E.k)
    relations=0
    for be in old.b_elements():
        smu=old.wsub(mu,old.b_weight(be))
        for sb in old.basis_weight(E.j-1,E.k,smu):
            image=defaultdict(int)
            for ab,c in old.insert_relation(sb,be,ts).items():
                addvec(image,ambient_reduction(E,old,ab),c)
            assert not clean(image),(mu,be,sb,clean(image))
            relations+=1
    # Action intertwining on every old quotient basis vector, all simple roots.
    comparisons=0
    for x in [(i+1,i) for i in range(E.n-1)]:
        nu,oldtgt,oldcols=oldE.action_root(x,mu)
        tgt=E.space(nu)
        assert tgt.dim==oldtgt.dim,(nu,tgt.dim,oldtgt.dim)
        for j in range(src.dim):
            image1=action_poly_basis(E,x,ambient_reduction(E,old,oldsrc.lift_free(j)))
            image2=defaultdict(int)
            for i,c in oldcols[j].items():
                addvec(image2,ambient_reduction(E,old,oldtgt.lift_free(i)),c)
            assert clean(image1,p)==clean(image2,p),(mu,x,j,image1,clean(image2,p))
            comparisons+=1
    return {'weight':mu,'dimension':src.dim,'exact_relations':relations,
            'quotient_action_comparisons_mod_p':comparisons}


def main():
    start=time.time();report={'integral_lie_bracket_checks':0,'quotient_checks':[]}
    # Exhaust all normal basis elements for selected small A2 modules.
    for a,b in [(0,1),(1,1),(1,2),(2,2)]:
        E=NormalFormE(3,a,b)
        bases=[]
        for s,pairs in E._ug.items():
            for ps in pairs.values():
                for Ms in E.exterior_n_by_weight(a+s).values():
                    for U,G in ps:
                        for M in Ms: bases.append((U,G,M))
        count=lie_checks(E,bases)
        report['integral_lie_bracket_checks']+=count
        print('A2 a,b',a,b,'basis count',len(bases),'exact Lie checks',count,flush=True)
    # Exercise the exact target a8 module in all three filtration components.
    E=NormalFormE(6,8,2)
    active=[]
    for p in permutations(range(6)):
        if invlen(p) in (5,6,7):
            mu=dot(6,p)
            if E.space(mu).dim: active.append(mu)
    samples=[];per_s=defaultdict(int)
    for mu in active:
        for basis in E.space(mu).basis:
            s=len(basis[0])
            if per_s[s]<5:
                samples.append(basis);per_s[s]+=1
    count=lie_checks(E,samples)
    report['integral_lie_bracket_checks']+=count
    print('A5 a8 sampled basis counts by s',dict(per_s),'exact Lie checks',count,flush=True)
    # The next center column has b=3. Exhaust a complete sl_4 module and
    # exercise all four filtration components in a targeted sl_6 example.
    E4=NormalFormE(4,3,3)
    bases=[]
    for s,pairs in E4._ug.items():
        for ps in pairs.values():
            for Ms in E4.exterior_n_by_weight(E4.a+s).values():
                for U,G in ps:
                    for M in Ms: bases.append((U,G,M))
    count=lie_checks(E4,bases)
    report['integral_lie_bracket_checks']+=count
    report['b3_sl4_full_basis_count']=len(bases)
    report['b3_sl4_exact_lie_checks']=count
    print('A3 b3 full basis',len(bases),'exact Lie checks',count,flush=True)
    E3=NormalFormE(6,8,3)
    samples=[];per_s=defaultdict(int)
    for p in permutations(range(6)):
        if invlen(p) in (4,5,6):
            for basis in E3.space(dot(6,p)).basis:
                s=len(basis[0])
                if per_s[s]<3:
                    samples.append(basis);per_s[s]+=1
            if len(samples)==12:break
    count=lie_checks(E3,samples)
    report['integral_lie_bracket_checks']+=count
    report['b3_sl6_sample_counts']=dict(per_s)
    report['b3_sl6_exact_lie_checks']=count
    print('A5 b3 sample counts',dict(per_s),'exact Lie checks',count,flush=True)
    import sl6_targeted_module as old
    for d in range(7,11):
        if d not in old.WEDGE_N: old.WEDGE_N[d]=old.wedge_factor(old.n_w,d)
    oldE=old.TargetedE(E.j,E.k)
    # Diverse dimensions and filtration components: deterministically selected.
    selected=[]
    for mu in active:
        S=E.space(mu)
        if (not selected or any(len(v[0])==2 for v in S.basis)
            or (len(selected)<8 and S.dim>=5)):
            selected.append(mu)
            if len(selected)>=12: break
    for mu in selected:
        r=compare_quotient(E,mu,oldE,old)
        report['quotient_checks'].append(r)
        print('quotient check',r,flush=True)
    report['seconds']=time.time()-start
    report['status']='PASS'
    with open('audit_module_normal_form_result.json','w') as f:
        json.dump(report,f,indent=2)
    print(json.dumps({k:v for k,v in report.items() if k!='quotient_checks'},indent=2),flush=True)


if __name__=='__main__': main()
