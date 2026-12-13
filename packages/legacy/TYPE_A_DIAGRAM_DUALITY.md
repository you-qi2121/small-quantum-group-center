# Diagram symmetry for the asymmetric b=3 candidates

Date: 2026-12-13.

This reduction concerns the full standard quotient module E, and consequently
BGG cohomology, rather than merely its T-character.

Let J be the antidiagonal permutation matrix and set

\[
\tau(X)=-JX^{\mathsf T}J^{-1},\qquad X\in\mathfrak{sl}_m.
\]

This Lie algebra automorphism preserves the upper triangular subalgebra,
the lower triangular subalgebra, and the diagonal Cartan. It sends each positive
root e_i-e_j to e_(m+1-j)-e_(m+1-i), again positive. It also preserves the trace
pairing: tr(tau(X)tau(Y))=tr(XY).

The standard quotient construction of E uses symmetric and exterior powers of
u,g,n and the map Delta from b, whose components are inclusion and the adjoint
action expressed using the trace-dual pairing. All these operations intertwine
tau. Thus applying tau to every tensor factor descends to an isomorphism from
E to its tau twist, preserving the bidegree. This includes the mixed Delta
relations; no decomposition of E as a B-module is being assumed.

The group automorphism g -> J(g^{-1})^{\mathsf T}J^{-1} preserves the chosen
Borel, so gives a compatible automorphism of G/B. The associated bundle and
its sheaf cohomology are therefore isomorphic to their tau twists.

On dominant weights the twist sends

\[
(\lambda_1,\ldots,\lambda_m)
\longmapsto(-\lambda_m,\ldots,-\lambda_1),
\qquad \omega_i\longmapsto\omega_{m-i}.
\]

Hence the multiplicities of the following two representations agree in every
bidegree and every cohomological degree:

\[
L_{2\omega_1+\omega_{m-2}}
\quad\text{and}\quad
L_{\omega_2+2\omega_{m-1}}.
\]

For the uniform b=3 list, all the other possible nonzero highest weights are
fixed by this symmetry. Thus there are only five nontrivial families to compute
up to this diagram automorphism. In SL6, computing the family with e-coordinate
highest weight (2,0,0,0,-1,-1) also settles the family (1,1,0,0,0,-2).

The exact character output `sl6_b3_full_support.json` confirms equality of
the complete chain dimensions for this pair in every a=3,...,15. The proof
above is stronger than that character check: it identifies the full
cohomologies with the appropriate twist.
