"""Explicit checks of the negative-transpose convention on non-simple roots.

Run: python flag_audit_non_simple_twist.py
Creates flag_audit_non_simple_twist.json; changes no existing certificate.
"""

from collections import defaultdict
from fractions import Fraction
import hashlib
import json
from pathlib import Path

from flag_audit_positive_F import PositiveF, clean, inverse
from typeA_bgg_maps import TypeABGGMaps
from typeA_bgg_certificate import load_maps
from typeA_shapovalov import TypeAShapovalov


def compare_negative_brackets(n):
    F=PositiveF(n,0,0)
    S=TypeAShapovalov(n)
    generators=[]
    for z in range(F.N):
        generators.extend([((z,),(),()),((),(z,),()),((),(),(z,))])
    tests=0
    naive_failures=0
    for x,(b,a) in enumerate(S.roots):
        for y,(d,c) in enumerate(S.roots):
            for basis in generators:
                lhs=defaultdict(int)
                for mid,k in F.root(c,d,basis).items():
                    for target,v in F.root(a,b,mid).items():lhs[target]+=k*v
                for mid,k in F.root(a,b,basis).items():
                    for target,v in F.root(c,d,mid).items():lhs[target]-=k*v
                rhs=defaultdict(int)
                for z,k in S.bracket(x,y):
                    j,i=S.roots[z]
                    for target,v in F.root(i,j,basis).items():rhs[target]-=k*v
                # Both arguments of the bracket carry a minus, so LHS has
                # plus sign; its output must carry the single minus on RHS.
                assert clean(lhs)==clean(rhs),(n,x,y,basis,lhs,rhs)
                if clean(lhs)!={t:-k for t,k in clean(rhs).items()}:
                    naive_failures+=1
                tests+=1
    return {'n':n,'all_negative_matrix_unit_bracket_tests':tests,
            'naive_unsigned_transpose_failures':naive_failures,'passed':True}


def diagnostic_word_vs_pbw():
    B=TypeABGGMaps(4,(2,0,0,-2))
    cache=Path('audit_bgg_block_validation/A3_2theta_block.jsonl')
    B.maps=load_maps(cache)
    F=PositiveF(4,3,3)
    source=inverse((1,3,0,2));target=inverse((2,3,0,1))
    poly=B.maps[source,target]
    expression=[((2,1,0),-12),((1,2,0),16),
                ((0,2,1),9),((0,1,2),-12)]
    count=0
    for basis in F.space(tuple(-x for x in B.dotwt[source])):
        direct=defaultdict(int)
        for word,c in expression:
            for t,a in F.simple_word(word,basis).items():direct[t]+=c*a
        twisted=F.twisted_pbw(poly,B.S,basis)
        assert twisted=={t:-Fraction(c) for t,c in clean(direct).items()}
        count+=1
    return {'source_vectors_checked':count,
            'simple_word_to_twisted_PBW_overall_sign':-1,
            'reason':'total simple-root height is three',
            'PBW_terms':[[[list(B.S.roots[z]) for z in word],str(c)]
                         for word,c in sorted(poly.items())],
            'operator_cache_sha256':hashlib.sha256(cache.read_bytes()).hexdigest(),
            'passed':True}


def main():
    result={'status':'PASS',
            'convention':'tau(E_ba)=-E_ab; each PBW term receives (-1)^PBW_length',
            'matrix_unit_checks':[compare_negative_brackets(n) for n in (4,5)],
            'diagnostic_simple_word_vs_PBW':diagnostic_word_vs_pbw(),
            'source_sha256':{name:hashlib.sha256(Path(name).read_bytes()).hexdigest()
                             for name in ('flag_audit_non_simple_twist.py',
                                          'flag_audit_positive_F.py',
                                          'typeA_shapovalov.py')}}
    path=Path('flag_audit_non_simple_twist.json')
    path.write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2))


if __name__=='__main__':main()
