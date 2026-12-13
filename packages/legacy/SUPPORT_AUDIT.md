# Independent complete support audit for SL6

Date: 2026-12-13

This calculation reproduces the earlier support pruning independently of the
earlier targeted-weight scripts. It computes **all** dominant highest weights
whose BGG term in the center's cohomological degree can be nonzero. It computes
no differential and therefore does not establish occurrence of any surviving
candidate.

## Input character and complete inversion

Write N=m(m-1)/2 and i=a-b. The input T-character is

    E_(a+b)^(-2a) = sum_(s=0)^b Sym^s(u) tensor exterior^(b-s)(u)
                                      tensor exterior^(a+s)(n).

All multiplicities are exact integers. Exterior characters are obtained by
multiplying factors (1+t*e^alpha), and symmetric characters by truncated
products (1-t*e^alpha)^(-1). Every total dimension is checked against

    sum_s binomial(N+s-1,s) binomial(N,b-s) binomial(N,a+s).

For each occurring weight nu, let x=2(nu+rho). If x has a repeated entry,
there is no dominant integral lambda with nu=w dot lambda, since lambda+rho
would be strictly decreasing. Otherwise sort x into strictly decreasing order
x_sorted. There is a unique permutation p with x[p[k]]=x_sorted[k]. Then

    lambda_k = (x_sorted[k] - 2rho_k)/2,
    length(p) = number of inversions of p.

Successive sorted entries differ by positive even integers. Consequently
lambda is integral and dominant. This recovers every possible lambda and its
unique Weyl degree. Summing the character multiplicities therefore gives the
complete BGG chain dimensions for each lambda, and retaining degree a-b gives
the exhaustive candidate list for the center bidegree.

The program uses balanced-radix integer encoding of root-lattice weights to
speed up character convolutions. The radix exceeds twice the maximum possible
coordinate size, so additions introduce no ambiguity. The last coordinate is
recovered from the zero-sum condition. This is an injective exact encoding, not
a probabilistic hash or a finite-field calculation.

## Independent small-rank controls

For m=2 and m=3, every character with b<=2 was compared with direct enumeration
of symmetric monomials and exterior subsets. For every occurring weight, the
sorting-based inverse was compared with enumeration of every Weyl permutation.
All controls passed. The test examines different algorithms for the same
mathematical objects, rather than merely comparing an implementation with itself.

## SL6 conclusions

In the half triangle b<a and a+b<=15:

* b=1, a=2,...,14: the only candidate is lambda=0.
* b=2, a=3,...,11: the only candidates are 0 and theta=omega_1+omega_5.
* b=2, a=12,13: the only candidate is 0.

Thus all previous b1/b2 support assertions are independently confirmed. In
particular the b1 column is G-trivial, while the remaining b2 problem consists
precisely of nine adjoint multiplicity calculations.

The complete adjoint chain dimensions agree with the earlier dimension file:

| a | Nonzero (degree, dimension) pairs | Euler characteristic |
|---|---|---:|
| 3 | (0,19), (1,172), (2,861), (3,2249), (4,2762), (5,1485), (6,337), (7,30) | 43 |
| 4 | (0,3), (1,38), (2,309), (3,1443), (4,3337), (5,3456), (6,1519), (7,276), (8,18) | -27 |
| 5 | (1,2), (2,48), (3,429), (4,1943), (5,3886), (6,3311), (7,1177), (8,184), (9,18), (10,2) | -24 |
| 6 | (2,2), (3,54), (4,502), (5,2056), (6,3523), (7,2454), (8,715), (9,115), (10,14) | 77 |
| 7 | (3,2), (4,54), (5,443), (6,1730), (7,2510), (8,1392), (9,337), (10,47) | -69 |
| 8 | (4,2), (5,33), (6,319), (7,1159), (8,1352), (9,564), (10,95) | 12 |
| 9 | (6,18), (7,181), (8,576), (9,503), (10,125) | 35 |
| 10 | (7,7), (8,67), (9,195), (10,95) | -40 |
| 11 | (9,16), (10,30) | 14 |

For a=8 the incoming center differential is C5 -> C6 and the outgoing one is
C6 -> C7. The nonzero C4 term means injectivity of C5 -> C6 cannot be assumed.

The b3 candidate list is also confirmed and sharpened by the following ranges:

| Nonzero highest weight | Values of a where the center-degree term is nonzero |
|---|---|
| theta | 4,...,12 |
| omega_2+omega_4 | 4,...,12 |
| 2omega_3 | 4,...,11 |
| omega_2+2omega_5 | 4,...,10 |
| 2omega_1+omega_4 | 4,...,10 |
| 2theta | 4,...,7 |

The zero highest weight occurs in every listed b3 bidegree as well.

## Reproduction and files

Run with standard Python 3; there are no third-party dependencies:

    python3 typeA_support_audit.py --n 6 --max-b 3 --output sl6_support_audit.json

The JSON file records every candidate, all of its BGG chain dimensions, and
the relevant character dimensions. The text file records the run output.
The full b1,b2,b3 run took 2.67 seconds in this workspace.

The audit establishes support exclusions only. It does not establish
z_0=z_0^G for SL6, SL7, or SL8, and does not validate BGG differential maps.
