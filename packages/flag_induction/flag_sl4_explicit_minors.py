#!/usr/bin/env python3
"""Exact integer matrices giving the two numerical inputs for SL6 induction.

The matrices are in the established Serre-dual E-module convention. No
modular lift is used: every PBW operator is evaluated over Q and all entries
are checked integral. The selected minors have determinants 16 and 384.
"""
from fractions import Fraction
import hashlib
import json
from pathlib import Path
import sympy as sp

from typeA_bgg_maps import TypeABGGMaps
from typeA_bgg_certificate import load_maps, deterministic_signs
from typeA_normal_form import NormalFormE, poly_action

ROOT=Path(__file__).resolve().parent

def main():
    B=TypeABGGMaps(4,(2,0,0,-2))
    cache=ROOT/'audit_bgg_block_validation/A3_2theta_block.jsonl'
    maps=load_maps(cache);signs,_=deterministic_signs(B)
    results=[]
    for r,s in [(3,3),(3,4)]:
        stem=ROOT/f'flag_sl4_r{r}_s{s}_hh2_mod1000003'
        record=json.loads(stem.with_suffix('.json').read_text())
        q=record['E_cohomology_degree'];E=NormalFormE(4,6-r,s,None)
        sources=record['vertices'][str(q)];targets=record['vertices'][str(q+1)]
        to={tuple(v['permutation']):v['offset'] for v in targets}
        D=sp.zeros(sum(v['dimension'] for v in targets),sum(v['dimension'] for v in sources))
        for src in sources:
            w=tuple(src['permutation']);mu=B.dotwt[w]
            assert E.space(mu).dim==src['dimension']
            for v in B.covers[w]:
                if v not in to:continue
                for column in range(src['dimension']):
                    _,image=poly_action(E,mu,{column:1},maps[w,v],B.S)
                    for row,c in image.items():
                        c=Fraction(c)*signs[w,v]
                        assert c.denominator==1
                        D[to[v]+row,src['offset']+column]=c.numerator
        pivots=record['differentials'][str(q)]['rank_witness_pivots']
        rr=[p['row'] for p in pivots];cc=[p['column'] for p in pivots]
        minor=D.extract(rr,cc);det=int(minor.det())
        assert det=={(3,3):16,(3,4):384}[r,s]
        assert len(cc)==D.cols and len(set(cc))==D.cols
        basis_labels={}
        for degree,entries in [(q,sources),(q+1,targets)]:
            labels=[]
            for vertex in entries:
                w=tuple(vertex['permutation'])
                for basis in E.space(B.dotwt[w]).basis:
                    U,G,M=basis
                    labels.append({'permutation':w,'weight':B.dotwt[w],
                        'symmetric_upper_roots':[E.u_roots[z] for z in U],
                        'exterior_upper_roots':[E.u_roots[z] for z in G],
                        'exterior_lower_roots':[E.n_roots[z] for z in M]})
            basis_labels[str(degree)]=labels
        results.append({'n':4,'F_bidegree':[r,s],'Hochschild_degree':2,
            'E_parameters':{'a':6-r,'b':s,'cohomological_degree':q},
            'matrix_shape':list(D.shape),'integer_matrix':[[int(x) for x in D.row(i)] for i in range(D.rows)],
            'selected_rows':rr,'selected_columns':cc,
            'integer_minor':[[int(x) for x in minor.row(i)] for i in range(minor.rows)],
            'integer_determinant':det,'injective':True,'coordinate_bases':basis_labels})
        print(r,s,'shape',D.shape,'minor',minor.tolist(),'det',det,flush=True)
    output={'status':'PASS','arithmetic':'Exact rational evaluation, all entries integral; exact determinants.',
        'source_sha256':{f:hashlib.sha256((ROOT/f).read_bytes()).hexdigest() for f in [
            'flag_sl4_explicit_minors.py','typeA_normal_form.py','typeA_bgg_maps.py','typeA_bgg_certificate.py']},
        'operator_cache_sha256':hashlib.sha256(cache.read_bytes()).hexdigest(),'cases':results}
    (ROOT/'FLAG_SL4_EXPLICIT_INTEGER_MINORS.json').write_text(json.dumps(output,indent=2)+'\n')

if __name__=='__main__':main()
