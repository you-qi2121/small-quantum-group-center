"""Exact audits of the PBW BGG map convention used in the type-A project.

Run with no arguments for small-rank regression checks and an independent A2
closed-form comparison.  To audit a trusted, locally generated map cache:

    python audit_bgg_maps.py --cache cache.jsonl --n 6 --lambda 1,0,0,0,0,-1

JSONL records have the format {'edge': [source, target], 'poly': [[word, coeff], ...]}.
A pickle cache is also supported and must contain an edge -> PBW polynomial
dictionary, or a dictionary with a 'maps' entry. Do not load pickles from
untrusted sources.

Reference for the closed formula: Hemelsoet--Voorhaar, arXiv:2104.05113,
Corollary 2.13. Their f_12=[f_1,f_2] is -E_31 in our matrix-unit convention.
"""

import argparse
import json
import pickle
import time
from collections import defaultdict
from math import comb, prod
from pathlib import Path

import sympy as sp

from typeA_bgg_maps import TypeABGGMaps


def cleaned(poly):
    return {tuple(w): sp.Rational(c) for w, c in poly.items() if c}


def audit_maps(bgg, prime=1000003, target_lengths=None):
    """Check weights, singular-vector equations, all completed diamonds.

    A diamond is checked whenever all four maps are available, even if only
    a narrower target interval is requested for singular-vector checks.
    Missing edges are reported, never silently treated as zero.
    """
    start = time.monotonic()
    failures = []
    map_count = 0
    denominator_primes = set()
    for edge, raw in bgg.maps.items():
        source, target = edge
        if target_lengths is not None and bgg.length[target] not in target_lengths:
            continue
        poly = cleaned(raw)
        map_count += 1
        if not poly:
            failures.append(["zero_map", str(edge)])
        degree = bgg.diffdeg(edge)
        for word, coeff in poly.items():
            actual_degree = tuple(sum(bgg.S.deg[z][i] for z in word)
                                  for i in range(bgg.n - 1))
            if actual_degree != degree:
                failures.append(["incorrect_weight", str(edge), str(word)])
            denominator = int(sp.denom(coeff))
            denominator_primes.update(int(p) for p in sp.factorint(denominator))
            if denominator % prime == 0:
                failures.append(["nonintegral_at_prime", str(edge), str(coeff)])
        for i in range(bgg.n - 1):
            raised = defaultdict(lambda: sp.Rational(0))
            for word, coeff in poly.items():
                for result, c in bgg.S.e_on_word(i, word, bgg.dotwt[source]).items():
                    raised[result] += coeff * c
            if any(raised.values()):
                failures.append(["not_singular", str(edge), i])

    checked_squares = 0
    incomplete_squares = 0
    for s, t1, u, t2 in bgg.diamonds:
        edges = [(s, t1), (t1, u), (s, t2), (t2, u)]
        if not all(edge in bgg.maps for edge in edges):
            incomplete_squares += 1
            continue
        checked_squares += 1
        lhs = bgg.mul(bgg.maps[(t1, u)], bgg.maps[(s, t1)])
        rhs = bgg.mul(bgg.maps[(t2, u)], bgg.maps[(s, t2)])
        if cleaned(lhs) != cleaned(rhs):
            failures.append(["noncommuting_square", str((s, t1, u, t2))])

    missing = [edge for edge in bgg.edges
               if edge not in bgg.maps
               and (target_lengths is None or bgg.length[edge[1]] in target_lengths)]
    return {
        "n": bgg.n,
        "lambda_e_coordinates": bgg.lam,
        "prime": prime,
        "maps_checked": map_count,
        "available_maps": len(bgg.maps),
        "total_edges": len(bgg.edges),
        "completed_diamonds_checked": checked_squares,
        "incomplete_diamonds": incomplete_squares,
        "missing_requested_edges": len(missing),
        "coefficient_denominator_primes": sorted(denominator_primes),
        "failures": failures,
        "passed": not failures and not missing,
        "elapsed_seconds": round(time.monotonic() - start, 3),
    }


def closed_formula_a2(ell):
    """Compare the published formula with the computed s1 -> s1s2 map."""
    bgg = TypeABGGMaps(3, (ell, 0, -ell))
    bgg.solve()
    f1, f2, f12 = [bgg.S.idx[r] for r in ((1, 0), (2, 1), (2, 0))]
    formula = defaultdict(lambda: sp.Rational(0))
    for r in range(ell + 2):
        word = (f12,) * r + (f2,) * (ell + 1 - r) + (f1,) * (ell + 1 - r)
        coefficient = ((-1) ** r * comb(ell + 1, r)
                       * prod(2 * ell + 2 - j for j in range(r)))
        for canonical_word, c in bgg.S.canonical(word).items():
            formula[canonical_word] += coefficient * c
    computed = bgg.maps[((1, 0, 2), (1, 2, 0))]
    return {
        "lambda": [ell, 0, -ell],
        "published_formula_matches": cleaned(formula) == cleaned(computed),
        "number_of_terms": len(cleaned(formula)),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache")
    parser.add_argument("--n", type=int, default=6)
    parser.add_argument("--lambda", dest="highest", default="1,0,0,0,0,-1")
    parser.add_argument("--prime", type=int, default=1000003)
    parser.add_argument("--targets", help="Comma-separated target lengths to audit")
    parser.add_argument("--output", default="audit_bgg_results.json")
    args = parser.parse_args()
    if args.cache:
        highest = tuple(int(x) for x in args.highest.split(","))
        bgg = TypeABGGMaps(args.n, highest)
        if Path(args.cache).suffix == ".jsonl":
            maps = {}
            for line in Path(args.cache).read_text().splitlines():
                if not line.strip():
                    continue
                record = json.loads(line)
                edge = tuple(map(tuple, record["edge"]))
                maps[edge] = {tuple(word): sp.Rational(coefficient)
                              for word, coefficient in record["poly"]}
            bgg.maps = maps
        else:
            with open(args.cache, "rb") as handle:
                maps = pickle.load(handle)
            bgg.maps = maps.get("maps", maps)
        targets = None if args.targets is None else set(map(int, args.targets.split(",")))
        result = audit_maps(bgg, args.prime, targets)
    else:
        cases = [(3, (0, 0, 0)), (3, (1, 0, -1)), (3, (2, 0, -2)),
                 (4, (0, 0, 0, 0)), (4, (1, 0, 0, -1))]
        audits = []
        for n, highest in cases:
            bgg = TypeABGGMaps(n, highest)
            bgg.solve()
            audits.append(audit_maps(bgg, args.prime))
        result = {"small_rank_audits": audits,
                  "independent_A2_formula_checks": [closed_formula_a2(ell) for ell in range(4)]}
    with open(args.output, "w") as handle:
        json.dump(result, handle, indent=2)
        handle.write("\n")
    print(json.dumps(result, indent=2))
    if args.cache:
        assert result["passed"], "BGG map audit failed; inspect the JSON report"
    else:
        assert all(x["passed"] for x in result["small_rank_audits"])
        assert all(x["published_formula_matches"] for x in result["independent_A2_formula_checks"])


if __name__ == "__main__":
    main()
