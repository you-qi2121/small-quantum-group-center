"""Independent edge-case check of the uniform b=1/b=2 cut obstruction.

This enumerates all signed roots (not just Weyl transforms attainable from a
given character summand), so it tests a weaker necessary condition containing
all cases used in the proof. It does not compute BGG cohomology.
"""

from itertools import product
import json
from pathlib import Path


def prefixes(vector):
    return tuple(sum(vector[:r]) for r in range(1, len(vector)))


def check(n):
    roots = []
    for i in range(n):
        for j in range(n):
            if i == j:
                continue
            v = [0]*n
            v[i], v[j] = 1, -1
            roots.append(tuple(v))
    cuts = [prefixes(root) for root in roots]
    theta = (1,) + (0,)*(n-2) + (-1,)
    theta_cuts = prefixes(theta)
    admissible_one_root = [root for root, cut in zip(roots, cuts)
                           if all(c >= d for c, d in zip(cut, theta_cuts))]
    assert admissible_one_root == [theta]
    patterns = [(2,) + (0,)*(n-2) + (-2,)]
    if n >= 3:
        patterns += [(2,) + (0,)*(n-3) + (-1,-1),
                     (1,1) + (0,)*(n-3) + (-2,)]
    if n >= 4:
        patterns += [(1,1) + (0,)*(n-4) + (-1,-1)]
    results = []
    for highest in patterns:
        highest_cuts = prefixes(highest)
        maximum_height = -1
        distinct_maximum = -1
        admissible = 0
        for i, j in product(range(len(roots)), repeat=2):
            delta_cuts = tuple(cuts[i][r]+cuts[j][r]-highest_cuts[r]
                               for r in range(n-1))
            if min(delta_cuts) < 0:
                continue
            admissible += 1
            # Positive-root cone membership suffices. Every positive root has
            # height >=1, so height(delta) bounds the cardinality of B.
            height = sum(delta_cuts)
            maximum_height = max(maximum_height, height)
            if i != j:
                distinct_maximum = max(distinct_maximum, height)
        assert maximum_height <= 2
        assert distinct_maximum <= 1
        results.append({"highest_weight": highest,
                        "admissible_ordered_signed_root_pairs": admissible,
                        "max_height_of_delta": maximum_height,
                        "max_height_with_distinct_roots": distinct_maximum})
    return {"n": n, "b1_only_possible_root": theta, "mass_two_patterns": results}


def main():
    result = {"purpose": "Independent finite checks of the uniform support proof's cut bounds",
              "ranks": [check(n) for n in range(2,9)], "passed": True}
    Path("audit_uniform_support_results.json").write_text(json.dumps(result, indent=2)+"\n")
    for record in result["ranks"]:
        print("SL",record["n"],"mass-two patterns",len(record["mass_two_patterns"]),
              "maxima",[(x["max_height_of_delta"],x["max_height_with_distinct_roots"])
                        for x in record["mass_two_patterns"]])


if __name__ == "__main__":
    main()
