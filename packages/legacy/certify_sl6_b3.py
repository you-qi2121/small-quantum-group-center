#!/usr/bin/env python3
"""Check completed SL6 b=3 rank certificates and list exactly what remains.

Run from any directory: python /absolute/path/certify_sl6_b3.py
The script reads the completed JSON/NPZ pairs present when it starts. It checks
matrix hashes and independent selected-minor determinants, without reranking
the original large rectangular matrices. Re-run after additional cases finish.

Cache files may have grown after a computation. A recorded historical cache
must be an exact byte prefix of the current cache, ending at a JSONL boundary,
and all its maps must agree with a currently audited cache prefix. This permits
append-only extension, never arbitrary modification. An updated rational audit
can supersede the historical audit because the historical operators themselves
are checked to occur unchanged in the updated audited set.

The conclusion uses the characteristic-zero negative-HH theorem and the
integral module lattice, as documented in BGG_STRUCTURAL_SHORTCUTS.md and
MODULE_NORMAL_FORM.md. A smaller modular rank is not called a counterexample.
"""
import argparse
from collections import defaultdict
import hashlib
import json
from pathlib import Path
import sys
import time

import numpy as np
import sympy as sp

from typeA_bgg_maps import TypeABGGMaps
from typeA_bgg_certificate import deterministic_signs
from verify_sl6_adjoint_b2 import matrix_digest


WEIGHTS={
    (1,0,0,0,0,-1):'theta',
    (1,1,0,0,-1,-1):'omega2_omega4',
    (1,1,1,-1,-1,-1):'2omega3',
    (1,1,0,0,0,-2):'omega2_2omega5',
    (2,0,0,0,-1,-1):'2omega1_omega4',
    (2,0,0,0,0,-2):'2theta',
}

VERMA_LEADING_METHOD=(
    'Verma Hom uniqueness after exact singular-vector checks; '
    'exact PBW leading-term comparison')
EXPANDED_METHOD='exact full PBW product expansion over Q'
EXACT_DIAMOND_METHODS={VERMA_LEADING_METHOD,EXPANDED_METHOD}
SUPERSEDING_FULL_CACHES={
    'sl6_omega2_omega4_bgg_maps.jsonl':
        'sl6_omega2_omega4_bgg_maps_full.jsonl',
}


def sha(data):
    return hashlib.sha256(data).hexdigest()


def read_json(path):
    return json.loads(Path(path).read_text())


def determinant_of_selected_minor(A,p):
    """Exact modular determinant; eliminate only currently nonzero rows.

    Input is already the selected square minor, not the original differential.
    p<2^26 ensures scalar modular products cannot overflow signed int64.
    """
    assert p<2**26
    A=np.array(A,dtype=np.int64,copy=True)%p
    assert A.ndim==2 and A.shape[0]==A.shape[1]
    value=1
    for k in range(len(A)):
        nz=np.flatnonzero(A[k:,k])
        if not len(nz):return 0
        q=k+int(nz[0])
        if q!=k:
            A[[q,k]]=A[[k,q]];value=-value%p
        pivot=int(A[k,k]);value=value*pivot%p
        rows=np.flatnonzero(A[k+1:,k])+k+1
        if len(rows):
            factors=A[rows,k]*pow(pivot,-1,p)%p
            A[rows,k+1:]=(A[rows,k+1:]
                         -factors[:,None]*A[k,k+1:][None,:])%p
    return value


class Provenance:
    def __init__(self,root):
        self.root=root
        self.snapshots={}
        self.prefix_maps={}
        self.bgg={}
        self.sign_info=None
        self.audit_records={}

    def snapshot(self,name):
        if name not in self.snapshots:
            self.snapshots[name]=(self.root/name).read_bytes()
        return self.snapshots[name]

    def get_bgg(self,lam):
        if lam not in self.bgg:self.bgg[lam]=TypeABGGMaps(6,lam)
        return self.bgg[lam]

    def prefix(self,name,digest):
        key=(name,digest)
        if key in self.prefix_maps:return self.prefix_maps[key]
        data=self.snapshot(name)
        h=hashlib.sha256();used=[];found=False
        for line in data.splitlines(keepends=True):
            used.append(line);h.update(line)
            if h.hexdigest()==digest:
                found=True;break
        assert found,('recorded cache is not an exact JSONL prefix',name,digest)
        prefix=b''.join(used)
        assert prefix.endswith(b'\n'),('non-terminated cache record',name)
        maps={}
        for line in prefix.decode().splitlines():
            if not line.strip():continue
            r=json.loads(line);edge=tuple(map(tuple,r['edge']))
            poly={tuple(word):sp.Rational(c) for word,c in r['poly']}
            if edge in maps:
                assert maps[edge]==poly,('conflicting repeated edge',name,edge)
            maps[edge]=poly
        info={'file':name,'sha256':digest,'bytes':len(prefix),
              'current_snapshot_bytes':len(data),'maps':len(maps),
              'prefix_of_extended_cache':len(prefix)!=len(data)}
        self.prefix_maps[key]=(maps,info)
        return maps,info

    def legacy_adjoint_binding(self,cache_name,audit_name,audit_bytes):
        # This legacy audit predates an embedded cache hash. The prior complete
        # b2 package binds both the exact audit and exact cache in its manifest.
        assert cache_name=='sl6_adjoint_bgg_maps_full.jsonl'
        assert audit_name=='audit_bgg_sl6_full.json'
        manifest=json.loads(self.snapshot('MANIFEST.json'))
        oldcert_bytes=self.snapshot('SL6_B2_CERTIFICATE.json')
        oldcert=json.loads(oldcert_bytes)
        assert manifest[audit_name]['sha256']==sha(audit_bytes)
        assert manifest['SL6_B2_CERTIFICATE.json']['sha256']==sha(oldcert_bytes)
        digest=oldcert['source_sha256'][cache_name]
        assert manifest[cache_name]['sha256']==digest
        return digest,{'method':'legacy complete b2 certificate and manifest',
                       'manifest_sha256':sha(self.snapshot('MANIFEST.json')),
                       'b2_certificate_sha256':sha(oldcert_bytes)}

    def check(self,record):
        lam=tuple(record['highest_weight_e']);B=self.get_bgg(lam)
        cache_name=record['operator_cache_file']
        historical,history_info=self.prefix(cache_name,record['operator_cache_sha256'])
        audit_name=record['rational_operator_audit_file']
        audit_bytes=self.snapshot(audit_name);audit=json.loads(audit_bytes)
        assert audit['passed'] and not audit['failures']
        assert audit['n']==6
        assert tuple(audit.get('lambda_e_coordinates',audit.get('highest_weight')))==lam
        assert audit.get('missing_requested_edges',0)==0
        assert audit['maps_checked']==audit['available_maps']
        if 'operator_cache_sha256' in audit:
            bound_hash=audit['operator_cache_sha256']
            binding={'method':'embedded rational-audit cache hash'}
        else:
            bound_hash,binding=self.legacy_adjoint_binding(cache_name,audit_name,audit_bytes)
        audited,audited_info=self.prefix(cache_name,bound_hash)
        assert len(audited)==audit['available_maps']
        assert all(e in audited and audited[e]==poly for e,poly in historical.items()),\
            ('historical operators not all in current audited prefix',cache_name)
        if audit.get('requested_minimum_target_length',1)>1:
            # Earlier high-degree cases used a partial cache. Bind them to the
            # completed graph by exact comparison of *all* historical maps,
            # preserving the original matrix records and their cache bytes.
            full_cache_name=SUPERSEDING_FULL_CACHES[cache_name]
            full_audit_name=str(Path(full_cache_name).with_suffix('.audit.json'))
            full_audit_bytes=self.snapshot(full_audit_name)
            full_audit=json.loads(full_audit_bytes)
            assert full_audit['passed'] and not full_audit['failures']
            assert full_audit['n']==6 and tuple(full_audit['lambda_e_coordinates'])==lam
            assert full_audit['requested_minimum_target_length']==1
            assert full_audit['missing_requested_edges']==0
            assert full_audit['missing_edges_entire_graph']==0
            assert full_audit['maps_checked']==full_audit['available_maps']==len(B.edges)
            full_maps,full_info=self.prefix(full_cache_name,full_audit['operator_cache_sha256'])
            assert len(full_maps)==len(B.edges)
            assert all(e in full_maps and full_maps[e]==poly for e,poly in audited.items()),\
                ('partial and full audited operators differ',cache_name,full_cache_name)
            binding={'method':'embedded full-graph audit hash and exact partial-to-full map comparison',
                     'partial_audit_file':audit_name,'partial_audit_sha256':sha(audit_bytes),
                     'partial_audited_cache':audited_info,
                     'partial_maps_compared':len(audited)}
            audit_name,audit_bytes,audit=full_audit_name,full_audit_bytes,full_audit
            audited,audited_info=full_maps,full_info
        method=audit.get('diamond_verification_method')
        if method is not None:
            assert method in EXACT_DIAMOND_METHODS, ('unrecognized rational audit method',method)
        else:
            method='legacy exact rational audit; method metadata absent'
        allowed=set(B.edges)
        assert set(audited)<=allowed
        assert all(audited.values())
        pbw_word_count=0
        for edge,poly in audited.items():
            for word,coefficient in poly.items():
                assert all(isinstance(z,int) and 0<=z<len(B.S.roots) for z in word), \
                    ('invalid PBW root index',cache_name,edge,word)
                assert tuple(sorted(word))==word, ('noncanonical PBW word',cache_name,edge,word)
                assert coefficient, ('zero PBW coefficient',cache_name,edge,word)
                pbw_word_count+=1
        if method==VERMA_LEADING_METHOD:
            assert audit.get('canonical_PBW_words_verified') is True
            assert audit['canonical_PBW_words_checked']==pbw_word_count
        complete_diamonds=sum(all(e in audited for e in
            [(s,t1),(t1,u),(s,t2),(t2,u)]) for s,t1,u,t2 in B.diamonds)
        assert audit['completed_diamonds_checked']==complete_diamonds
        assert audit['incomplete_diamonds']==len(B.diamonds)-complete_diamonds
        if 'requested_minimum_target_length' in audit:
            threshold=audit['requested_minimum_target_length']
            assert threshold==1, ('full-graph rational audit required',audit_name,threshold)
            assert all(e in audited for e in B.edges if B.length[e[1]]>=threshold)
        else:
            assert audit['incomplete_diamonds']==0
            assert len(audited)==len(B.edges)
            assert audit['completed_diamonds_checked']==len(B.diamonds)
        if self.sign_info is None:
            _,self.sign_info=deterministic_signs(B)
        assert record['sign_system']==self.sign_info
        p=record['prime']
        assert p not in audit['coefficient_denominator_primes']
        audit_info={'file':audit_name,'sha256':sha(audit_bytes),
                    'recorded_historical_audit_sha256':record['rational_operator_audit_sha256'],
                    'historical_audit_matches_current':sha(audit_bytes)==record['rational_operator_audit_sha256'],
                    'available_maps':audit['available_maps'],
                    'maps_checked':audit['maps_checked'],
                    'completed_diamonds_checked':audit['completed_diamonds_checked'],
                    'diamond_verification_method':method,
                    'full_product_expansion_claimed':method==EXPANDED_METHOD,
                    'canonical_PBW_words_checked':pbw_word_count,
                    'binding':binding,'audited_cache':audited_info}
        if not audit_info['historical_audit_matches_current']:
            audit_info['supersession_reason']='Current full-graph audit covers every historical operator unchanged.'
        self.audit_records[(audit_name,sha(audit_bytes))]=audit_info
        return B,historical,history_info,audit_info


def verify_case(path,root,support_candidates,provenance):
    record_bytes=path.read_bytes();r=json.loads(record_bytes)
    assert r['n']==6 and r['b']==3
    a=r['a'];i=a-3;lam=tuple(r['highest_weight_e']);p=r['prime']
    assert 3<=a<=15 and i==r['i'] and r['j']==a+3 and r['k']==-2*a
    assert p==1000003 and sp.isprime(p)
    assert lam in WEIGHTS
    candidate=support_candidates[(a,lam)]
    dims={int(q):int(d) for q,d in r['all_chain_dimensions'].items()}
    assert dims=={int(q):int(d) for q,d in candidate['chain_dimensions'].items()}
    incoming=sum((-1)**(i-1-q)*dims.get(q,0) for q in range(i))
    target=dims.get(i,0)-incoming
    assert 0<=incoming<=dims.get(i,0)
    assert incoming==r['rational_incoming_rank_from_negative_HH_vanishing']
    assert target==r['outgoing_rank_required_for_vanishing']
    for name,digest in r['source_sha256'].items():
        assert sha(provenance.snapshot(name))==digest,('source changed',name)
    B,maps,history_info,audit_info=provenance.check(r)
    vertices={}
    for qs,rows in r['vertices'].items():
        q=int(qs);running=0;seen={}
        for v in rows:
            w=tuple(v['permutation']);d=v['dimension']
            assert w in B.length and B.length[w]==q
            assert tuple(v['weight'])==B.dotwt[w]
            assert d>0 and v['offset']==running
            assert w not in seen
            seen[w]=v;running+=d
        assert running==dims.get(q,0)
        vertices[q]=seen
    used=set()
    for qs in r['differentials']:
        q=int(qs)
        assert q in vertices and q+1 in vertices
        for w in vertices[q]:
            for v in B.covers[w]:
                if v in vertices[q+1]:
                    assert (w,v) in maps
                    used.add((w,v))
    denominators=sorted({int(c.q) for e in used for c in maps[e].values()})
    assert denominators==r['coefficient_denominators_used']
    assert all(d%p for d in denominators)
    npz_path=path.with_suffix('.npz')
    minor_records=[]
    with np.load(npz_path,allow_pickle=False) as matrices:
        assert set(matrices.files)=={'D'+q for q in r['differentials']}
        for qs,d in sorted(r['differentials'].items(),key=lambda x:int(x[0])):
            q=int(qs);D=matrices['D'+qs]
            assert D.dtype==np.dtype('int64')
            assert list(D.shape)==d['shape']==[dims.get(q+1,0),dims.get(q,0)]
            assert matrix_digest(D)==d['sha256_int64_little_endian']
            assert int(np.count_nonzero(D))==d['nonzero_entries']
            if D.size:assert int(D.min())>=0 and int(D.max())<p
            rank=d['rank_mod_p'];pivots=d['rank_witness_pivots']
            rr=[v['row'] for v in pivots];cc=[v['column'] for v in pivots]
            assert len(rr)==len(set(rr))==rank
            assert len(cc)==len(set(cc))==rank
            assert all(0<=x<D.shape[0] for x in rr)
            assert all(0<=x<D.shape[1] for x in cc)
            det=determinant_of_selected_minor(D[np.ix_(rr,cc)],p)
            assert det,('zero selected minor',path.name,q)
            if q==i:assert rank<=target
            if q==i-1:assert rank<=incoming
            minor_records.append({'degree':q,'rank_lower_bound':rank,
                'matrix_shape':list(D.shape),'matrix_sha256':d['sha256_int64_little_endian'],
                'minor_rows':rr,'minor_columns':cc,'determinant_mod_p':int(det)})
            print('checked',path.stem,'d'+qs,'minor',rank,'det',det,flush=True)
        # Composition assertions in the case record are retained as diagnostics;
        # the outgoing-only proof uses audited rational BGG squares instead.
        for key,d in r['compositions'].items():
            assert d['nonzero_entries']==0
    lower=r['differentials'][str(i)]['rank_mod_p']
    certified=lower==target
    assert bool(r['characteristic_zero_vanishing_certified'])==certified
    return {'a':a,'b':3,'i':i,'label':WEIGHTS[lam],
            'highest_weight_e':list(lam),'chain_dimension':dims.get(i,0),
            'outgoing_target_dimension':dims.get(i+1,0),
            'rational_incoming_rank':incoming,'required_outgoing_rank':target,
            'outgoing_rank_lower_bound':lower,
            'characteristic_zero_vanishing_certified':certified,
            'cohomology_multiplicity_upper_bound_over_Q':target-lower,
            'record_file':path.name,'record_sha256':sha(record_bytes),
            'npz_file':npz_path.name,'npz_sha256':sha(npz_path.read_bytes()),
            'historical_operator_cache':history_info,
            'current_rational_audit':audit_info,
            'minor_certificates':minor_records}


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--root',type=Path,default=Path(__file__).resolve().parent)
    ap.add_argument('--output',default='SL6_B3_CERTIFICATE')
    args=ap.parse_args();root=args.root.resolve();started=time.monotonic()
    support_path=root/'sl6_b3_full_support.json'
    support_bytes=support_path.read_bytes();support=json.loads(support_bytes)
    assert support['n']==6 and support['b']==3
    assert sorted(row['a'] for row in support['rows'])==list(range(3,16))
    candidates={}
    for row in support['rows']:
        a=row['a'];assert row['b']==3 and row['target_cohomological_degree']==a-3
        for c in row['candidates']:
            lam=tuple(c['highest_weight_e'])
            if any(lam):
                assert lam in WEIGHTS
                assert c['target_chain_dimension']==c['chain_dimensions'][str(a-3)]
                assert (a,lam) not in candidates
                candidates[a,lam]=c
    provenance=Provenance(root);completed=[];rejected=[]
    inputs=sorted(root.glob('sl6_a*_b3_*_mod1000003.json'))
    for path in inputs:
        try:
            completed.append(verify_case(path,root,candidates,provenance))
        except Exception as exc:
            rejected.append({'file':path.name,'error':repr(exc)})
            print('REJECTED',path.name,repr(exc),flush=True)
    completed.sort(key=lambda r:(r['label'],r['a']))
    resolved={}
    for row in completed:
        if row['characteristic_zero_vanishing_certified']:
            key=(row['a'],tuple(row['highest_weight_e']))
            assert key not in resolved
            resolved[key]={'method':'direct outgoing-minor certificate',
                           'record_file':row['record_file']}
    symmetry=[]
    for key,evidence in list(resolved.items()):
        a,lam=key;dual=tuple(-x for x in reversed(lam));dkey=(a,dual)
        if dkey in candidates and dkey not in resolved:
            resolved[dkey]={'method':'type-A diagram involution',
                            'source_highest_weight_e':list(lam),**evidence}
            resolved[dkey]['method']='type-A diagram involution'
            symmetry.append({'a':a,'b':3,'label':WEIGHTS[dual],
                'highest_weight_e':list(dual),'source_label':WEIGHTS[lam],
                'source_record_file':evidence['record_file']})
    unresolved=[]
    for (a,lam),c in sorted(candidates.items()):
        if (a,lam) in resolved:continue
        i=a-3;dims={int(q):d for q,d in c['chain_dimensions'].items()}
        incoming=sum((-1)**(i-1-q)*dims.get(q,0) for q in range(i))
        unresolved.append({'a':a,'b':3,'i':i,'label':WEIGHTS[lam],
            'highest_weight_e':list(lam),'dynkin_labels':c['dynkin_labels'],
            'chain_dimension':c['target_chain_dimension'],
            'rational_incoming_rank':incoming,
            'outgoing_rank_required':c['target_chain_dimension']-incoming})
    support_only=[a for a in range(3,16) if not any(key[0]==a for key in candidates)]
    complete_bidegrees=[a for a in range(3,16)
                        if all(key in resolved for key in candidates if key[0]==a)]
    source_names=['certify_sl6_b3.py','verify_typeA_center_bgg.py',
        'verify_sl6_adjoint_b2.py','typeA_normal_form.py','typeA_bgg_maps.py',
        'typeA_shapovalov.py','typeA_bgg_certificate.py','typeA_support_audit.py',
        'typeA_bgg_general_cache.py','VERMA_LEADING_DIAMOND_AUDIT.md',
        'audit_bgg_maps.py','BGG_STRUCTURAL_SHORTCUTS.md','MODULE_NORMAL_FORM.md',
        'UNIFORM_B3_SUPPORT_LEMMA.md','UNIFORM_B3_SUPPORT_REVIEW.md']
    certificate={
        'status':'PASS' if not rejected else 'REJECTED_INPUTS_PRESENT',
        'n':6,'b':3,'prime':1000003,
        'scope':'All completed supplied b=3 calculation pairs; full support for a=3,...,15.',
        'full_center_or_normality_claim':False,
        'entire_b3_column_proved_G_trivial':not unresolved and not rejected,
        'support_file':support_path.name,'support_sha256':sha(support_bytes),
        'number_of_nontrivial_support_candidates':len(candidates),
        'number_of_direct_calculations_checked':len(completed),
        'number_of_resolved_candidates':len(resolved),
        'direct_calculations':completed,'symmetry_propagated_vanishings':symmetry,
        'support_only_G_trivial_bidegrees':support_only,
        'all_nontrivial_types_eliminated_bidegrees':complete_bidegrees,
        'unresolved_candidates':unresolved,'rejected_inputs':rejected,
        'rational_audits_used':list(provenance.audit_records.values()),
        'rational_diamond_verification_methods':sorted({
            a['diamond_verification_method'] for a in provenance.audit_records.values()}),
        'diagonal_theorem_used':False,
        'minor_verification':'Every listed selected square minor has its determinant independently recomputed modulo p; the large rectangular matrices are not reranked.',
        'composition_verification':'Rational BGG square audits supply the complex identity. Stored optional modular composition assertions are diagnostics and were not recomputed by this script.',
        'lifting_argument':'Negative-HH vanishing forces exactness below i=a-b over Q, so the incoming rank is the alternating sum of preceding chain dimensions. Hence rank_Q(d_i)<=dim C^i-rank_Q(d_(i-1)). An invertible selected modular minor of that size gives the opposite inequality. The integral free module basis and invertible PBW denominators justify reduction. Diagram symmetry transports proven zero multiplicities to dual highest weights in the same bidegree.',
        'source_sha256':{name:sha((root/name).read_bytes()) for name in source_names},
        'seconds':round(time.monotonic()-started,3)}
    output=root/args.output
    output.with_suffix('.json').write_text(json.dumps(certificate,indent=2)+'\n')
    lines=['SL6 b=3 certificate: '+certificate['status'],
       'No full-center or normality claim.',
       'Direct checked calculations: '+str(len(completed)),
       'Resolved nontrivial support candidates: '+str(len(resolved))+'/'+str(len(candidates)),
       'Bidegrees with all nontrivial types eliminated: '+str(complete_bidegrees),
       'Support-only cases: '+str(support_only),'',
       'a | type | C^i | forced rank incoming over Q | outgoing minor size | certified']
    for r in completed:
        lines.append(' | '.join(str(r[k]) for k in
           ('a','label','chain_dimension','rational_incoming_rank',
            'outgoing_rank_lower_bound','characteristic_zero_vanishing_certified')))
    lines += ['','Additional cases by diagram symmetry:']
    lines += [f"a={r['a']}: {r['source_label']} -> {r['label']}" for r in symmetry]
    lines += ['','Unresolved candidates (support alone does not imply cohomology):']
    lines += [f"a={r['a']}, {r['label']}: C^i={r['chain_dimension']}, outgoing target rank={r['outgoing_rank_required']}" for r in unresolved]
    if rejected:
        lines+=['','Rejected inputs:']+[str(r) for r in rejected]
    lines+=['','Exact rational diamond verification methods:']
    lines+=certificate['rational_diamond_verification_methods']
    lines += ['',certificate['lifting_argument'],'',f"Verification seconds: {certificate['seconds']}"]
    text='\n'.join(lines)+'\n';output.with_suffix('.txt').write_text(text)
    print(text)
    if rejected:sys.exit(1)


if __name__=='__main__':main()
