# B4: certified degree-zero and degree-one entries

This continuation adds ten exact full cell dimensions, including Lefschetz
reflections, to the original 33 edge entries. All ten cells contain only
trivial G-modules. The atlas now has **43 of 153 exact entries**, with exact-cell
subtotal **789**. The full center dimension remains unknown, with the previous
lower bound of 4,243 unchanged.

| Atlas coordinates (a,b) | Sheaf coordinates (i,j) | Dimension | Reflected atlas cell |
|---|---|---:|---|
| (1,1) | (0,2) | 1 | (15,15) |
| (2,2) | (0,4) | 1 | (14,14) |
| (3,3) | (0,6) | 1 | (13,13) |
| (2,1) | (1,3) | 4 | (15,14) |
| (3,2) | (1,5) | 4 | (14,13) |

The exact G-decompositions are respectively C, C, C, C^4 and C^4.
The [differential certificate](differential-certificate.json) records every
candidate highest weight, matrix dimension, nonzero-entry count, matrix SHA-256
digest and modular rank. The [combined computation](certified-computation.json)
adds these full cells to the preserved [initial receipt](initial-computation.json).

## Reproduction

From the atlas checkout, with Python 3.10 or later:

```sh
python tools/b4_differentials.py
python tools/verify_b4.py
```

Both use only the Python standard library. The first command rebuilds the
integer matrices, checks the integral compositions and repeats every rank
calculation. The second also verifies the initial computation and combined
catalog. Atlas validation invokes this full B4 replay before publishing.
The [source](https://github.com/you-qi2121/small-quantum-group-center/blob/main/tools/b4_differentials.py)
does not rely on a saved rank claim without recomputing it.

## Integral coefficient-module model

We realize so(9) on the basis e_1,...,e_4,e_-1,...,e_-4,e_0 for the symmetric
form pairing e_i with e_-i and giving e_0 norm one. Positive-root matrices are
E_(i,j)-E_(-j,-i), E_(i,-j)-E_(j,-i), and E_(i,0)-E_(0,-i); negative-root
matrices are their transposes. The Cartan basis is E_(i,i)-E_(-i,-i).
These root vectors need not have Chevalley normalization: nonzero rescaling
of a simple root generator does not change the ranks of the BGG maps.

Every matrix commutator is checked against this 36-dimensional integral Lie
basis. Polynomial factors use the action dual to that on the negative
nilradical, vertical exterior factors use its adjoint action, and horizontal
factors use the adjoint action followed by the quotient relation
`b = -phi(b)`. Here phi(b) is the canonical tensor representing ad(b) on the
negative nilradical. In particular the horizontal factor is not assigned a
naive tensor-product action. Exterior signs are retained when reducing terms.

This implements the quotient and Borel action in
[Hemelsoet–Voorhaar, Corollary 2.18 and Lemma 2.19](https://arxiv.org/abs/2104.05113).
The verifier checks root weights of the action tensors and the simple-generator
commutator relations on all 50 source monomials of the first degree-zero cell.
Each generated source-space dimension is checked against its independently
computed character.

## First two differentials

Write n_i = <lambda+rho,alpha_i^vee>. The degree-zero map from the lambda
weight space to the s_i dot lambda weight space is f_i^(n_i).

For the degree-two target s_j s_i, put M = n_j - A[j][i] n_i. The map from
the s_i term is f_j^M. The map from the s_j term has the opposite sign and
operator

```text
Q = sum_(k=0)^(-A[j][i]*n_i) binom(M,k)
      (ad f_j)^k(f_i^n_i) f_j^(M-k-n_j).
```

Serre relations truncate the expansion and give
`Q f_j^n_j = f_j^M f_i^n_i`. Commuting pairs are included only once. These
are precisely the degree-one BGG maps, with compatible signs on each diamond.
For every tested highest weight and every degree-zero basis vector, the
implementation checks **d1*d0 = 0 over the integers**, before rank reduction.

## Why the certificates give characteristic-zero equalities

Sparse elimination modulo the prime 1,000,003 gives a lower bound on the
rational rank of each integer differential. For degree zero, this gives an
upper bound of one for the trivial multiplicity and zero for every other
candidate. The nonzero powers of the symplectic bivector attain the bound one.

For degree one, subtracting the two modular ranks from dim K^1 gives an upper
bound of four for the trivial multiplicity and zero for every nontrivial
candidate. Lefschetz injection from H^1(X,Omega_X^1), whose dimension is four,
attains the bound. Thus these are exact multiplicities over characteristic
zero, not computations of cohomology asserted solely from reduction modulo
a prime.

Borel–Weil–Bott screening exhausts the possible highest weights in each tested
degree. The G-equivariant Lefschetz isomorphism then gives the reflected full
cells. No full dimension is filled in for any other interior cell.
