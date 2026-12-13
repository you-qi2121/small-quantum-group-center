# SL6 b=4: exact support shortlist for a=4,...,11

Date: 2026-12-13. **Exploratory support calculation only.** No BGG matrix or
cohomology multiplicity was computed for this column in this calculation.

The exact T-character and complete dominant inversion give fourteen candidates
in total, including the trivial representation. The thirteen nonzero types
form nine families under diagram duality. The rows below are exhaustive for
the indicated range, including the diagonal a=4.

| Highest weight, grouping diagram-dual pairs | Values of a where the degree a-4 term is nonzero |
|---|---|
| theta | 4,...,11 |
| omega_2+omega_4 | 4,...,11 |
| 2omega_3 | 4,...,11 |
| 2omega_1+omega_4; omega_2+2omega_5 | 4,...,11 |
| 2theta | 4,...,9 |
| 3omega_2; 3omega_4 | 4,...,9 |
| 3omega_1+omega_3; omega_3+3omega_5 | 4,...,7 |
| omega_1+omega_2+omega_3; omega_3+omega_4+omega_5 | 4,...,10 |
| omega_1+omega_2+omega_4+omega_5 | 4 only |

The last four rows are new families compared with the b=3 shortlist. Every
surviving positive-mass-four type is in the pair 3omega_2,3omega_4. All other
nonzero candidates have positive mass at most three.

## Small future targets

These are chain dimensions, not dimensions of center summands. For the new
family 3omega_2 (and its dual), the local chain dimensions
(dim C^(i-1),dim C^i,dim C^(i+1)), i=a-4, are:

| a | Local chain dimensions |
|---|---|
| 4 | (0,2,49) |
| 5 | (0,2,81) |
| 6 | (0,4,92) |
| 7 | (0,4,78) |
| 8 | (0,3,47) |
| 9 | (0,1,15) |

For 3omega_1+omega_3 (and its dual), the corresponding triples for a=4,5,6,7
are (0,4,65), (0,2,77), (0,2,70), (0,1,47). For
omega_1+omega_2+omega_4+omega_5, the only target is a=4 with triple (0,1,22).
Thus these particular future cases ask only for injectivity of small outgoing
maps. They have not been verified here.

No nonzero cohomology is forced by the elementary neighboring-dimension bound:
for every nontrivial candidate in this range,

    dim C^i <= dim C^(i-1) + dim C^(i+1).

This observation does not establish vanishing. It means this support scan has
not found a counterexample whose nonzero cohomology is forced without computing
differentials.

## Reproduction

Run `python3 sl6_b4_support_shortlist.py` in the project directory. It uses
`typeA_support_audit.py`, exact integer character arithmetic, and the previously
described independent A1/A2 controls. The run took 6.568 seconds.

`sl6_b4_support_shortlist.json` records every candidate's full chain dimensions
and a type-wise summary. `sl6_b4_support_shortlist.txt` records local triples
and Euler characteristics. This is a rank-six computation, not a uniform b=4
support theorem for every m.
