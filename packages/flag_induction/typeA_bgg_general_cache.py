"""Build and audit rational type-A BGG maps for a supplied dominant weight.

Examples (run in this project directory):

  python typeA_bgg_general_cache.py --highest-weight 1,1,0,0,-1,-1 \
    --minimum-target-length 8 --cache sl6_omega2_omega4_bgg_maps.jsonl
  python typeA_bgg_general_cache.py --highest-weight 1,1,1,-1,-1,-1 \
    --minimum-target-length 7 --cache sl6_2omega3_bgg_maps.jsonl

The cache is checkpointed after every exact PBW division. Its metadata prevents
accidental reuse for a different weight. Reducing --minimum-target-length on
a later invocation extends the same cache. Every available edge is checked
for the expected weight and Verma singular-vector equations; every complete
diamond is checked over Q. Signs solve the complete Bruhat diamond system.
"""

import argparse
import hashlib
import heapq
import json
from pathlib import Path
import resource
import time
from functools import lru_cache
from collections import defaultdict, OrderedDict

import sympy as sp

from audit_bgg_maps import audit_maps
from typeA_bgg_certificate import (CertifiedMaps, deterministic_signs,
                                   load_maps, pack_edge, pack_poly)
from typeA_shapovalov import TypeAShapovalov


class BoundedCanonical:
    """Retain at most a fixed number of PBW terms, with exact recomputation.

    The original recursive straightening routine is unchanged. Only memoized
    results are evicted; eviction cannot change any coefficient. Ordered PBW
    words need no recursion and are not retained. The single-result guard
    stops an unexpectedly huge calculation before it is treated as routine.
    """

    def __init__(self, shapovalov, max_terms=50000, max_entries=2048,
                 max_single_terms=100000):
        self.shapovalov=shapovalov
        self.max_terms=max_terms
        self.max_entries=max_entries
        self.max_single_terms=max_single_terms
        self.cache=OrderedDict()
        self.terms=0
        self.maximum_terms_seen=0
        self.maximum_single_result=0
        self.hits=0
        self.misses=0

    def __call__(self, word):
        word=tuple(word)
        if all(a<=b for a,b in zip(word,word[1:])):
            return {word:sp.Rational(1)}
        if word in self.cache:
            self.hits+=1
            self.cache.move_to_end(word)
            return self.cache[word]
        self.misses+=1
        result=TypeAShapovalov.canonical.__wrapped__(self.shapovalov,word)
        result={w:c for w,c in result.items() if c}
        size=len(result)
        self.maximum_single_result=max(self.maximum_single_result,size)
        assert size<=self.max_single_terms, ('single PBW result exceeds resource bound',size)
        if size<=self.max_terms:
            while self.cache and (self.terms+size>self.max_terms or len(self.cache)>=self.max_entries):
                _,old=self.cache.popitem(last=False)
                self.terms-=len(old)
            self.cache[word]=result
            self.terms+=size
            self.maximum_terms_seen=max(self.maximum_terms_seen,self.terms)
        return result

    def statistics(self):
        return {'retained_term_bound':self.max_terms,'retained_entry_bound':self.max_entries,
                'maximum_retained_terms':self.maximum_terms_seen,
                'maximum_single_polynomial_terms':self.maximum_single_result,
                'hits':self.hits,'misses':self.misses}


class TriangularMaps(CertifiedMaps):
    """Exact PBW division using the filtered leading monomial.

    PBW monomials are ordered by (length, lexicographic exponent vector).
    Commutators have smaller length, so the leading monomial of a product
    is the commutative product of the leading monomials, with coefficient 1.
    If K*X=R (or X*K=R) has a solution, its leading term is therefore forced.
    Successive subtraction computes the unique quotient without a dense
    linear system. A complete rational product check certifies each quotient.
    """

    max_division_steps = 10000

    @lru_cache(None)
    def monomial_key(self, word):
        exponent = [0]*len(self.S.roots)
        for z in word:
            exponent[z] += 1
        return len(word),tuple(exponent)

    def solve_division(self, known, rhs, deg, side):
        assert known and rhs
        known_lead = max(known,key=self.monomial_key)
        known_exponent = self.monomial_key(known_lead)[1]
        remainder = {w:sp.Rational(c) for w,c in rhs.items() if c}
        quotient = {}
        steps = 0
        while remainder:
            lead = max(remainder,key=self.monomial_key)
            lead_exponent = self.monomial_key(lead)[1]
            difference = tuple(a-b for a,b in zip(lead_exponent,known_exponent))
            assert all(x>=0 for x in difference), ('PBW nondivisibility',deg,side,lead,known_lead)
            word = tuple(z for z,multiplicity in enumerate(difference)
                         for _ in range(multiplicity))
            assert tuple(sum(self.S.deg[z][i] for z in word)
                         for i in range(self.n-1)) == tuple(deg)
            coefficient = remainder[lead]/known[known_lead]
            quotient[word] = quotient.get(word,sp.Rational(0))+coefficient
            candidate = {word:coefficient}
            product = (self.mul(known,candidate) if side=='left'
                       else self.mul(candidate,known))
            old_key = self.monomial_key(lead)
            for w,c in product.items():
                updated = remainder.get(w,sp.Rational(0))-c
                if updated:
                    remainder[w] = updated
                else:
                    remainder.pop(w,None)
            assert not remainder or self.monomial_key(max(remainder,key=self.monomial_key))<old_key
            steps += 1
            assert steps<=self.max_division_steps, ('division step bound',steps,deg)
        quotient = {w:c for w,c in quotient.items() if c}
        reconstructed = (self.mul(known,quotient) if side=='left'
                         else self.mul(quotient,known))
        assert reconstructed == rhs, ('failed exact PBW quotient certificate',deg,side)
        assert quotient
        self.maximum_division_steps_seen = max(getattr(self,'maximum_division_steps_seen',0),steps)
        return quotient


def audit_verma_leading(B, prime=1000003):
    """Exact diamond audit using one-dimensional Verma Hom spaces.

    First certify every edge as a nonzero homogeneous singular vector. Then
    both paths in any complete diamond are nonzero homomorphisms with the
    same Verma source and target, hence proportional. Their PBW leading
    coefficients and exponent vectors determine the proportionality scalar.
    Equal leading terms therefore certify equality of the entire products.
    """
    start=time.monotonic()
    failures=[]
    denominator_primes=set()
    leading={}
    pbw_words_checked=0
    for count,(edge,raw) in enumerate(B.maps.items(),1):
        source,target=edge
        poly={tuple(w):sp.Rational(c) for w,c in raw.items() if c}
        if not poly:
            failures.append(['zero_map',str(edge)])
            continue
        degree=B.diffdeg(edge)
        for word,coefficient in poly.items():
            assert all(isinstance(z,int) and 0<=z<len(B.S.roots) for z in word), \
                ('invalid PBW root index',edge,word)
            assert tuple(sorted(word))==word, ('noncanonical PBW word',edge,word)
            pbw_words_checked+=1
            actual=tuple(sum(B.S.deg[z][i] for z in word) for i in range(B.n-1))
            if actual!=degree:
                failures.append(['incorrect_weight',str(edge),str(word)])
            denominator=int(sp.denom(coefficient))
            denominator_primes.update(int(p) for p in sp.factorint(denominator))
            if denominator%prime==0:
                failures.append(['nonintegral_at_prime',str(edge),str(coefficient)])
        for i in range(B.n-1):
            raised=defaultdict(lambda:sp.Rational(0))
            for word,coefficient in poly.items():
                for result,c in B.S.e_on_word(i,word,B.dotwt[source]).items():
                    raised[result]+=coefficient*c
            if any(raised.values()):
                failures.append(['not_singular',str(edge),i])
        lead=max(poly,key=B.monomial_key)
        leading[edge]=(B.monomial_key(lead)[1],poly[lead])
        if count%500==0:
            print('audited_edge_singular_vectors',count,'seconds',
                  round(time.monotonic()-start,2),flush=True)
    assert not failures, failures
    checked=0
    incomplete=0
    for s,t1,u,t2 in B.diamonds:
        edges=[(s,t1),(t1,u),(s,t2),(t2,u)]
        if not all(e in B.maps for e in edges):
            incomplete+=1
            continue
        checked+=1
        (x0,c0),(x1,c1),(x2,c2),(x3,c3)=[leading[e] for e in edges]
        left=(tuple(a+b for a,b in zip(x0,x1)),c0*c1)
        right=(tuple(a+b for a,b in zip(x2,x3)),c2*c3)
        if left!=right:
            failures.append(['unequal_diamond_leading_terms',str((s,t1,u,t2))])
    missing=sum(e not in B.maps for e in B.edges)
    return {'n':B.n,'lambda_e_coordinates':list(B.lam),'prime':prime,
            'maps_checked':len(B.maps),'available_maps':len(B.maps),
            'total_edges':len(B.edges),'completed_diamonds_checked':checked,
            'incomplete_diamonds':incomplete,'missing_requested_edges':missing,
            'coefficient_denominator_primes':sorted(denominator_primes),
            'canonical_PBW_words_verified':True,
            'canonical_PBW_words_checked':pbw_words_checked,
            'failures':failures,'passed':not failures and not missing,
            'diamond_verification_method':'Verma Hom uniqueness after exact singular-vector checks; exact PBW leading-term comparison',
            'elapsed_seconds':round(time.monotonic()-start,3)}


def build(highest, minimum, path, prime=1000003, diamond_check='verma-leading'):
    highest = tuple(highest)
    n = len(highest)
    assert n >= 2 and sum(highest) == 0
    assert all(highest[i] >= highest[i+1] for i in range(n-1))
    N = n*(n-1)//2
    assert 1 <= minimum <= N
    path = Path(path)
    meta_path = path.with_suffix('.metadata.json')
    identity = {'n': n, 'highest_weight_e': list(highest),
                'format': 'edge-PBW-rational-jsonl-v1'}
    if meta_path.exists():
        assert json.loads(meta_path.read_text()) == identity, 'cache weight mismatch'
    else:
        assert not path.exists() or path.stat().st_size == 0, 'unidentified existing cache'
        meta_path.write_text(json.dumps(identity, indent=2)+'\n')

    B = TriangularMaps(n, highest)
    bounded_canonical=BoundedCanonical(B.S)
    B.S.canonical=bounded_canonical
    previous = load_maps(path)
    edge_set = set(B.edges)
    assert all(e in edge_set for e in previous)
    for edge, poly in previous.items():
        if edge in B.maps:
            assert poly == B.maps[edge], 'cached simple-root normalization mismatch'
    B.maps.update(previous)
    persisted = set(previous)
    started = time.monotonic()
    print('starting',identity,'minimum_target_length',minimum,
          'existing_maps',len(previous),flush=True)

    with path.open('a', buffering=1) as stream:
        def save(edge):
            stream.write(json.dumps({'edge':pack_edge(edge),
                                     'poly':pack_poly(B.maps[edge])})+'\n')
            persisted.add(edge)

        for edge in B.maps:
            if edge not in persisted:
                save(edge)
        # Prefer the smallest available surrounding PBW weight, as in the
        # published solver, instead of using the first diamond encountered.
        # Only diamonds incident to each newly solved edge need updating.
        edge_diamonds = defaultdict(list)
        diamond_edges = []
        diamond_degrees = []
        for index,(s,t1,u,t2) in enumerate(B.diamonds):
            edges = [(s,t1),(t1,u),(s,t2),(t2,u)]
            diamond_edges.append(edges)
            diamond_degrees.append(tuple(sum(B.dotwt[s][j]-B.dotwt[u][j]
                                             for j in range(i+1))
                                          for i in range(n-1)))
            for edge in edges:
                edge_diamonds[edge].append(index)
        queue = []
        best = {}

        def schedule(index):
            edges = diamond_edges[index]
            available = [edge in B.maps for edge in edges]
            if sum(available) != 3:
                return
            unknown = available.index(False)
            edge = edges[unknown]
            if B.length[edge[1]] < minimum:
                return
            degree = diamond_degrees[index]
            rhs_edges = edges[2:] if unknown<2 else edges[:2]
            score = (sum(degree),max(degree),
                     len(B.maps[rhs_edges[0]])*len(B.maps[rhs_edges[1]]),
                     -B.length[edge[1]])
            choice = (score,index,unknown)
            if edge not in best or choice<best[edge]:
                best[edge] = choice
                heapq.heappush(queue,(score,edge,index,unknown))

        for index in range(len(B.diamonds)):
            schedule(index)
        before = len(B.maps)
        while queue:
            score,edge,index,unknown = heapq.heappop(queue)
            if edge in B.maps or best.get(edge)!=(score,index,unknown):
                continue
            m0,m1,m2,m3 = [B.maps.get(e) for e in diamond_edges[index]]
            if unknown == 0:
                known,rhs,side = m1,B.mul(m3,m2),'left'
            elif unknown == 1:
                known,rhs,side = m0,B.mul(m3,m2),'right'
            elif unknown == 2:
                known,rhs,side = m3,B.mul(m1,m0),'left'
            else:
                known,rhs,side = m2,B.mul(m1,m0),'right'
            B.maps[edge] = B.solve_division(known,rhs,B.diffdeg(edge),side)
            save(edge)
            del best[edge]
            for incident in edge_diamonds[edge]:
                schedule(incident)
            if len(B.maps)%100 == 0:
                print('maps',len(B.maps),'seconds',round(time.monotonic()-started,2),flush=True)
        print('new_maps',len(B.maps)-before,'total_maps',len(B.maps),flush=True)

    requested_missing = [edge for edge in B.edges
                         if B.length[edge[1]] >= minimum and edge not in B.maps]
    assert not requested_missing, ('missing requested maps',requested_missing)
    counts = {str(q): {
        'available':sum(B.length[e[1]]==q for e in B.maps),
        'total':sum(B.length[e[1]]==q for e in B.edges)} for q in range(1,N+1)}
    print('construction_complete','maps',len(B.maps),'starting_exact_audit',flush=True)

    # Audit every available map, including the simple edges outside the scope.
    # Whole-graph missing edges outside the requested target range are allowed.
    audit = (audit_verma_leading(B,prime=prime) if diamond_check=='verma-leading'
             else audit_maps(B,prime=prime,target_lengths=None))
    if diamond_check=='expanded':
        audit['diamond_verification_method']='exact full PBW product expansion over Q'
    audit['missing_edges_entire_graph'] = audit.pop('missing_requested_edges')
    audit['requested_minimum_target_length'] = minimum
    audit['missing_requested_edges'] = len(requested_missing)
    audit['passed'] = not audit['failures'] and not requested_missing
    assert audit['passed'], audit
    operator_cache_sha256 = hashlib.sha256(path.read_bytes()).hexdigest()
    audit['operator_cache_sha256'] = operator_cache_sha256
    signs,sign_info = deterministic_signs(B)
    path.with_suffix('.signs.json').write_text(json.dumps([
        {'edge':pack_edge(edge),'sign':sign} for edge,sign in signs.items()])+'\n')
    path.with_suffix('.audit.json').write_text(json.dumps(audit,indent=2)+'\n')
    certificate = {
        'n':n,'highest_weight':list(highest),'minimum_target_length':minimum,
        'maps':len(B.maps),'all_cached_edges_singular':True,
        'complete_rational_squares_checked':audit['completed_diamonds_checked'],
        'diamond_verification_method':audit['diamond_verification_method'],
        'missing_requested_edges':len(requested_missing),
        'counts_by_target_length':counts,'sign_system':sign_info,
        'coefficient_denominator_primes':audit['coefficient_denominator_primes'],
        'max_denominator':max(int(c.q) for poly in B.maps.values() for c in poly.values()),
        'division_method':'exact PBW leading-term division with rational product verification',
        'square_selection':'least available total root height; incrementally updated',
        'maximum_division_steps':getattr(B,'maximum_division_steps_seen',0),
        'pbw_cache':bounded_canonical.statistics(),
        'operator_cache_sha256':operator_cache_sha256,
        'sha256':operator_cache_sha256,
        'seconds':round(time.monotonic()-started,3),'passed':True,
        'peak_rss_kib':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
    }
    path.with_suffix('.certificate.json').write_text(json.dumps(certificate,indent=2)+'\n')
    print(json.dumps(certificate,indent=2),flush=True)
    return certificate


if __name__ == '__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--highest-weight',required=True,help='Dominant integer e-coordinates, comma-separated')
    parser.add_argument('--minimum-target-length',type=int,required=True)
    parser.add_argument('--cache',required=True,type=Path)
    parser.add_argument('--prime',type=int,default=1000003)
    parser.add_argument('--diamond-check',choices=['verma-leading','expanded'],default='verma-leading')
    args=parser.parse_args()
    highest=tuple(map(int,args.highest_weight.split(',')))
    build(highest,args.minimum_target_length,args.cache,args.prime,args.diamond_check)
