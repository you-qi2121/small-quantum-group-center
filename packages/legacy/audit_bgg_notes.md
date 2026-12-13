# Audit of the BGG operators and finite-field certificates

Date: 2026-12-13. This note concerns the adjoint BGG computations; it does not
establish full G-invariance of the center for sl_6, sl_7, or sl_8.

## Operator orientation

The convention in `typeA_bgg_maps.py` agrees with the published implementation:
for a diamond s -> t1 -> u and s -> t2 -> u the unsigned identity is

    P(t1,u) P(s,t1) = P(t2,u) P(s,t2).

The rightmost operator acts first on a left U(n)-module. In terms of Verma
embeddings, v_t maps to P(s,t) v_s. U(n)-linearity makes the composite embedding
send v_u to P(t,u)P(s,t)v_s, giving precisely the same product order.

The program initializes simple-root powers, then solves exact PBW division
problems. Multiplication by a nonzero element of U(n) is injective because the
PBW filtration has an associated graded polynomial ring, which is a domain.
Thus a correctly solved division problem has a unique answer. Setting free
symbols to zero in the original solver is unnecessary; a certificate should
instead check the resulting product equals the prescribed right-hand side.

Each generated nonzero map should have its expected weight and be annihilated
by all e_i when applied to the Verma highest-weight vector at the source.
These tests identify the map with the unique BGG edge, up to a nonzero scalar.
Checking all completed diamonds over Q, followed by the odd-parity sign equation
on every diamond, certifies the needed complex identities in characteristic
zero. It is not enough merely to observe D_out D_in = 0 modulo one prime.

For the complete S6 graph there are 720 vertices, 3708 edges, and 9234 diamonds.
The parity system has rank 2989 and hence 719 free signs. Rescaling the 720
vertex spaces by signs, modulo the common scalar, gives 719 independent
solutions of the homogeneous system because the graph is connected. Therefore
all solutions differ by vertex sign changes. This additionally confirms that
the chosen signs produce the standard BGG complex up to an isomorphism, once
the unsigned edge embeddings have the verified coherent normalization.

## Independent small-rank checks

`audit_bgg_maps.py` checks all maps and diamonds for:

| Type | Highest weight in e-coordinates | Edges | Diamonds | Failures |
| --- | --- | ---: | ---: | ---: |
| A2 | (0,0,0) | 8 | 4 | 0 |
| A2 | (1,0,-1) | 8 | 4 | 0 |
| A2 | (2,0,-2) | 8 | 4 | 0 |
| A3 | (0,0,0,0) | 58 | 63 | 0 |
| A3 | (1,0,0,-1) | 58 | 63 | 0 |

An additional comparison uses the explicit A2 formula in Hemelsoet--Voorhaar,
Corollary 2.13, independently of the square-solving routine. It matches exactly
for highest weights ell*theta with ell=0,1,2,3. Their f_12=[f_1,f_2] equals
-E_31 in our matrix-unit convention. Results are saved in
`audit_bgg_results.json`.

The independently audited complete SL6 adjoint cache
`sl6_adjoint_bgg_maps_full.jsonl` passes all 3708 edge weight and singular-vector
checks and all 9234 diamond identities over Q. Every coefficient is integral;
no edge or diamond is missing. The result is recorded in
`audit_bgg_sl6_full.json` and is reproducible with

```bash
python audit_bgg_maps.py --cache sl6_adjoint_bgg_maps_full.jsonl --n 6 --lambda 1,0,0,0,0,-1 --output audit_bgg_sl6_full.json
```

The Shapovalov routine uses the same valid operator orientation: for an edge
s -> t it solves e_i P(s,t)v_(s dot lambda)=0 at the source highest weight.
Independently normalized singular vectors need not obey the common unsigned
diamond normalization, so they cannot be assembled with arbitrary signs to
calculate a differential rank. They can establish individual edge-map
nonvanishing, as needed by a valid normalization-independent kernel argument.

## The integral module and exterior signs

Let S_Z be the symmetric algebra on the integral upper-triangular root lattice.
The map b -> g + phi(b), where phi is the matrix-unit adjoint action tensor,
has coefficient 1 in the b part of g. Consequently its image is a direct
summand of S_Z tensor (g_Z direct_sum n_Z), with quotient freely generated over
S_Z by u_Z direct_sum n_Z. Taking exterior powers gives an integral free model
with basis

    Sym^s(u) tensor Lambda^(b-s)(u) tensor Lambda^(a+s)(n).

This explains why the expected T-character is independent of the prime. It
also supplies a preferable computational basis with no modular quotient
choices and no hidden denominators in the Lie algebra action.

In the standard ordered tensor decomposition Lambda^r(g) tensor Lambda^(j-r)(n),
left wedge multiplication by phi(b) includes a factor (-1)^r. The historical
quotient code omits that factor. This alone is not an error: multiplying the
entire summand with g-degree r by (-1)^(r(r-1)/2) transforms the usual relation

    b wedge G + (-1)^r G tensor (phi(b) wedge N)

into a scalar multiple of

    b wedge G + G tensor (phi(b) wedge N).

The ambient Lie algebra action preserves r, so this change is equivariant.
Any direct normal-form implementation must consistently use its own exterior
ordering when comparing bases, not compare raw entries without this change.

## Exact characteristic-zero implication

Set R=Z_(p), where p=1000003. Suppose C is the intended BGG complex on finite
free R-modules and all rational BGG operator coefficients have denominators
prime to p. Then rank_Q(D) >= rank_Fp(D mod p), by a nonzero minor. If

    rank_Fp(D_in) + rank_Fp(D_out) = dim_Q(C^i),

and D_out D_in=0 in characteristic zero, then H^i(C tensor Q)=0. Indeed,
the sum of the two characteristic-zero ranks is at most dim(C^i) by the
complex identity and at least that dimension by the two modular minors.
Thus both inequalities are equalities. A second prime is unnecessary once
these hypotheses are established.

If using the historical modular quotient bases rather than the integral
normal-form basis, one must also justify that their dimensions equal the
characteristic-zero dimensions and the actions are the reductions of the
same quotient construction. RREF over F_p by itself supplies no such
identification. A free integral model, or correctly verified localized
quotient relations and ranks, supplies the missing bridge.

## Rechecked archived finite-field ranks

`audit_bgg_stored_ranks.py` independently loads the archived arrays, recomputes
their ranks and compositions, and records explicit nonsingular minors in
`audit_bgg_stored_ranks.json`. Index lists are zero based.

| (a,b) | Chain dimensions | Incoming rank | Outgoing rank | Determinants of selected minors mod p | Composite |
| --- | --- | ---: | ---: | --- | --- |
| (10,2) | 7,67,195 | 7 | 60 | 53333; 165696 | zero |
| (9,2) | 18,181,576 | 18 | 163 | 79999; 953497 | zero |

The modular cohomology dimensions are zero. The separate construction audit
and lifting argument, rather than the archived arrays alone, are what allow
one to interpret these as characteristic-zero vanishing results.

## Primary references

- Hemelsoet--Voorhaar, *On certain Hochschild cohomology groups for the small
  quantum group*, arXiv:2104.05113, Proposition 2.12, Corollary 2.13,
  Lemma 2.16, Corollary 2.18, Lemma 2.19, and Section 2.4:
  https://arxiv.org/html/2104.05113v1
- Published PBW map implementation:
  https://bgg-cohomology.readthedocs.io/en/latest/_modules/bggcohomology/compute_maps.html
- Published quotient implementation:
  https://bgg-cohomology.readthedocs.io/en/latest/_modules/bggcohomology/quantum_center.html

The integral freeness and rank-lifting arguments above are supplied here;
the cited paper states the corresponding module description over C.
