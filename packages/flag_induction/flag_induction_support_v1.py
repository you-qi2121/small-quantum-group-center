#!/usr/bin/env python3
"""Independent finite Pieri/BWB support iteration for the flag-induction note.

Version 1. Uses only Python's standard library and no project code. States are
exact sets of (k, lambda, r, s); multiplicities are deliberately not inferred.
Negative k values are retained. The only conditional deletions are the
explicit rank-four/rank-five k=2, 2theta bidegrees from Section 4.
"""
import argparse
from collections import defaultdict
from fractions import Fraction
from functools import lru_cache
import hashlib
from itertools import combinations
import json
from math import comb
from pathlib import Path
import resource
from time import monotonic

HERE = Path(__file__).resolve().parent
ASSUMED_BIDEGREES = {
    4: ((3,3),(3,4)),
    5: ((3,4),(3,5),(3,6),(3,7),(3,8),(4,4),(4,5),(4,6),(4,7),(5,5),(5,6)),
}


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def dual(lam):
    return tuple(-x for x in reversed(lam))


@lru_cache(maxsize=50000)
def horizontal(nu, c):
    """mu/nu is a horizontal c-strip iff mu interlaces nu."""
    n = len(nu)
    result = []
    tail = []

    def visit(i, remaining):
        if i == n:
            result.append((nu[0]+remaining,)+tuple(tail))
            return
        # nu_i <= mu_i <= nu_(i-1), including rational weights directly.
        for extra in range(min(remaining,nu[i-1]-nu[i])+1):
            tail.append(nu[i]+extra)
            visit(i+1,remaining-extra)
            tail.pop()

    visit(1,c)
    return tuple(result)


@lru_cache(maxsize=100000)
def vertical(nu, a):
    """One box in each of a distinct rows, retaining dominance."""
    result = []
    for rows in combinations(range(len(nu)),a):
        mu = list(nu)
        for j in rows:
            mu[j] += 1
        if all(mu[j] >= mu[j+1] for j in range(len(mu)-1)):
            result.append(tuple(mu))
    return tuple(result)


@lru_cache(maxsize=100000)
def bwb(mu, d):
    """Sort (-d,mu)+rho independently, then compare with the insertion formula."""
    m = len(mu)+1
    rho = tuple(range(m-1,-1,-1))
    shifted = tuple(x+y for x,y in zip((-d,)+mu,rho))
    if len(set(shifted)) != m:
        return None
    ordered = sorted(shifted,reverse=True)
    lam = tuple(x-y for x,y in zip(ordered,rho))
    i = sum(x > shifted[0] for x in shifted[1:])
    formula = tuple(x-1 for x in mu[:i])+(i-d,)+mu[i:]
    assert lam == formula
    assert sum(lam) == sum(mu)-d
    assert all(lam[j] >= lam[j+1] for j in range(m-1))
    return lam,i


def dimension(lam):
    value = Fraction(1)
    for i,j in combinations(range(len(lam)),2):
        value *= Fraction(lam[i]-lam[j]+j-i,j-i)
    assert value.denominator == 1
    return value.numerator


def controls():
    checks = 0
    for n in range(1,5):
        for nu in ((0,)*n,tuple(n-3-i for i in range(n))):
            for c in range(5):
                shapes = horizontal(nu,c)
                assert len(shapes) == len(set(shapes))
                assert all(sum(mu)-sum(nu) == c for mu in shapes)
                assert sum(dimension(mu) for mu in shapes) == dimension(nu)*comb(n+c-1,c)
                checks += 1
            for a in range(n+1):
                shapes = vertical(nu,a)
                assert len(shapes) == len(set(shapes))
                assert all(sum(mu)-sum(nu) == a for mu in shapes)
                assert sum(dimension(mu) for mu in shapes) == dimension(nu)*comb(n,a)
                checks += 1
    return {'Pieri_dimension_identities_checked':checks,
            'BWB_insertion_compared_with_full_sort_for_every_nonsingular_case':True,
            'determinant_twists_handled_by_integer_interlacing':True}


def encode(state):
    return [{'k':k,'highest_weight':lam,'bidegrees':sorted(rs)}
            for (k,lam),rs in sorted(state.items(),key=lambda item:(item[0][0],item[0][1]))]


def summarize(state):
    negative = {(k,lam):rs for (k,lam),rs in state.items() if k < 0}
    return {'pair_count':len(state),
            'quadruple_count':sum(len(rs) for rs in state.values()),
            'negative_k_pair_count':len(negative),
            'negative_k_quadruple_count':sum(len(rs) for rs in negative.values()),
            'k_min':min((k for k,lam in state),default=None),
            'k_max':max((k for k,lam in state),default=None)}


def excluded_candidates(state, n):
    result = []
    for (k,lam),rs in sorted(state.items()):
        witnesses = [(a,b) for a in range(1,n) for b in range(1,n-a+1)
                     if a+b == k and lam[a-1] >= a+1 and lam[n-b] <= -b-1]
        if witnesses:
            result.append({'k':k,'highest_weight':lam,'condition_indices_a_b':witnesses,
                           'bidegrees':sorted(rs),
                           'bidegrees_up_to_exchange':sorted({tuple(sorted(pair)) for pair in rs})})
    return result


def validate_state(state, n, cap):
    N = comb(n,2)
    for (k,lam),rs in state.items():
        assert k <= cap and len(lam) == n and sum(lam) == 0
        assert all(lam[j] >= lam[j+1] for j in range(n-1))
        assert rs == state.get((k,dual(lam)),set())
        assert {(s,r) for r,s in rs} == rs
        assert all(r >= 0 and s >= 0 and 0 <= r+s-k <= N for r,s in rs)


def advance(state, n, M):
    started = monotonic()
    cap = comb(M,2)-comb(n,2)
    rank = n-1
    by_weight = defaultdict(list)
    for (k,nu),rs in state.items():
        by_weight[nu].append((k,rs))
    raw = defaultdict(set)
    transition_count = 0
    singular_count = 0
    for nu, entries in by_weight.items():
        budget = cap+rank-min(k for k,rs in entries)
        for c in range(budget//2+1):
            horizontal_shapes = horizontal(nu,c)
            for A in range(min(rank,budget-2*c)+1):
                first_shapes = {mu for h in horizontal_shapes for mu in vertical(h,A)}
                for B in range(min(rank,budget-2*c-A)+1):
                    shapes = {mu for first in first_shapes for mu in vertical(first,B)}
                    d = A+B+c
                    outcomes = set()
                    for mu in shapes:
                        assert sum(mu) == d
                        answer = bwb(mu,d)
                        if answer is None:
                            singular_count += 1
                        else:
                            lam,i = answer
                            outcomes.add((lam,A+B+2*c-i))
                    transition_count += len(outcomes)
                    for lam,delta in outcomes:
                        for kprime,rs in entries:
                            k = kprime+delta
                            if k > cap:
                                continue
                            raw[k,lam].update((r+A+c,s+B+c) for r,s in rs)
    raw_summary = summarize(raw)
    intersected = {}
    for (k,lam),rs in raw.items():
        common = rs & raw.get((k,dual(lam)),set())
        if common:
            intersected[k,lam] = common
    validate_state(intersected,n,cap)
    return intersected,{
        'n':n,'K_n':cap,
        'before_duality_intersection':raw_summary,
        'after_duality_before_conditional_removal':summarize(intersected),
        'pieri_bwb_transition_outcomes':transition_count,
        'singular_pieri_terms_discarded':singular_count,
        'elapsed_seconds':monotonic()-started,
    }


def apply_conditional_removals(state,n):
    if n not in ASSUMED_BIDEGREES:
        return []
    lam = (2,)+(0,)*(n-2)+(-2,)
    key = (2,lam)
    listed = set(ASSUMED_BIDEGREES[n]) | {(s,r) for r,s in ASSUMED_BIDEGREES[n]}
    available = state.get(key,set())
    removed = available & listed
    unlisted = available-listed
    if unlisted:
        state[key] = unlisted
    else:
        state.pop(key,None)
    return [{'k':2,'highest_weight':lam,
             'assumed_bidegrees_up_to_exchange':ASSUMED_BIDEGREES[n],
             'actually_removed_bidegrees':sorted(removed),
             'remaining_unlisted_bidegrees':sorted(unlisted),
             'assumption_status':'Conditional until independently BGG-certified; no other deletion.'}]


def run(M, conditional):
    started = monotonic()
    state = {(0,(0,)):{(0,0)}}
    stages = []
    for n in range(2,M+1):
        state,stage = advance(state,n,M)
        stage['exclusion_candidates_before_conditional_removal'] = excluded_candidates(state,n)
        stage['support_before_conditional_removal'] = encode(state)
        stage['conditional_removals'] = apply_conditional_removals(state,n) if conditional else []
        stage['after_conditional_removal'] = summarize(state)
        stage['exclusion_candidates_after_conditional_removal'] = excluded_candidates(state,n)
        validate_state(state,n,stage['K_n'])
        stages.append(stage)
        print('M=%d mode=%s n=%d pairs=%d -> %d quadruples=%d negative_pairs=%d %.3fs' % (
            M,'conditional' if conditional else 'unfiltered',n,
            stage['after_duality_before_conditional_removal']['pair_count'],
            stage['after_conditional_removal']['pair_count'],
            stage['after_conditional_removal']['quadruple_count'],
            stage['after_conditional_removal']['negative_k_pair_count'],stage['elapsed_seconds']),flush=True)
    result = {
        'M':M, 'conditional_BGG_removals_enabled':conditional,
        'negative_k_retained':True,
        'stages':stages,'final_support':encode(state),
        'elapsed_seconds':monotonic()-started,
        'pair_counts_before_BGG_at_each_size':[
            stage['after_duality_before_conditional_removal']['pair_count'] for stage in stages],
        'theorem_3_1_checks':[
            {'n':stage['n'],'K_n':stage['K_n'],
             'K_n_covers_all_test_degrees':stage['K_n'] >= stage['n'],
             'candidates':stage['exclusion_candidates_before_conditional_removal']}
            for stage in stages if stage['n'] <= M-2],
        'final_k0_nontrivial_candidates':[
            record for record in encode(state) if record['k'] == 0 and any(record['highest_weight'])],
        'result_is_support_upper_bound_only':True,
    }
    if M == 7 and conditional:
        claimed = [31,329,710,698,260,1]
        result['source_note_pair_counts'] = claimed
        result['source_note_pair_counts_reproduced'] = result['pair_counts_before_BGG_at_each_size'] == claimed
    return result


def finite_check_records(candidate,n):
    records = []
    N = comb(n,2)
    lam = candidate['highest_weight']
    k = candidate['k']
    for r,s in candidate['bidegrees_up_to_exchange']:
        records.append({
            'n':n,'k':k,'highest_weight':lam,
            'dynkin_labels':[lam[j]-lam[j+1] for j in range(n-1)],
            'r':r,'s':s,'F_cohomological_degree':r+s-k,
            'Serre_dual_E_parameters':{'a':N-r,'b':s,'degree':N-r-s+k,
                                        'polyvector_degree':N-r+s,'fiber_weight':-2*(N-r)},
        })
    return records


def write_finite_checks(data,output):
    conditional_runs = [run for run in data['runs'] if run['conditional_BGG_removals_enabled']]
    if not conditional_runs:
        return
    chosen = max(conditional_runs,key=lambda run:run['M'])
    known_checks = []
    for stage in chosen['stages']:
        if stage['n'] in (4,5):
            for candidate in stage['exclusion_candidates_before_conditional_removal']:
                known_checks.extend(finite_check_records(candidate,stage['n']))
    rank_eight = next((run for run in conditional_runs if run['M']==8),None)
    future = []
    future_candidates = []
    if rank_eight:
        stage = next(stage for stage in rank_eight['stages'] if stage['n']==6)
        future_candidates = stage['exclusion_candidates_before_conditional_removal']
        for candidate in future_candidates:
            future.extend(finite_check_records(candidate,6))
    result = {
        'version':1,
        'support_certificate':output.name,
        'support_certificate_sha256':digest(output),
        'source_sha256':data['source_sha256'],
        'conditional_removal_checks':known_checks,
        'conditional_removal_check_count_up_to_r_s_exchange':len(known_checks),
        'n6_positive_HH_candidates_for_M8':future_candidates,
        'n6_positive_HH_checks_for_M8':future,
        'n6_check_count_up_to_r_s_exchange':len(future),
        'n6_distinct_bidegrees_up_to_exchange':sorted({(row['r'],row['s']) for row in future}),
        'n6_deletions_performed':False,
        'BGG_ranks_computed_by_this_script':False,
        'interpretation':'The n4/n5 rows are the only conditional deletions; n6 rows are future obligations.',
    }
    target = output.with_name(output.stem+'_checks.json')
    target.write_text(json.dumps(result,indent=2)+'\n')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--max-rank',choices=['7','8','both'],default='both')
    parser.add_argument('--mode',choices=['conditional','unfiltered','both'],default='both')
    parser.add_argument('--output',type=Path,default=HERE/'flag_induction_support_v1.json')
    args = parser.parse_args()
    output = args.output.resolve()
    validation = controls()
    runs = []
    sizes = (7,8) if args.max_rank == 'both' else (int(args.max_rank),)
    modes = (False,True) if args.mode == 'both' else (args.mode == 'conditional',)
    source = HERE/'type_A_flag_induction_source.txt'
    original_source_hash = digest(source)
    for M in sizes:
        for conditional in modes:
            runs.append(run(M,conditional))
            data = {
                'version':1,'arithmetic':'Exact integer support sets; no multiplicities or differential ranks.',
                'state_format':'(k,lambda) -> exact set of (r,s)',
                'duality_intersection':'At each fixed (k,r,s), retain a label only if its dual is present.',
                'negative_k_policy':'Retained, as in the source note; no negative-HH deletion is made.',
                'conditional_inputs':{str(n):pairs for n,pairs in ASSUMED_BIDEGREES.items()},
                'controls':validation, 'runs':runs,
                'source_sha256':{Path(__file__).name:digest(Path(__file__).resolve()),
                                 source.name:original_source_hash},
                'peak_rss_kib':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
            }
            # All support sets are preserved; compact JSON avoids inflating
            # roughly one million two-integer bidegrees with indentation.
            output.write_text(json.dumps(data,separators=(',',':'))+'\n')
            write_finite_checks(data,output)
    assert digest(source) == original_source_hash
    print('Output',output,'SHA256',digest(output),flush=True)


if __name__ == '__main__':
    main()
