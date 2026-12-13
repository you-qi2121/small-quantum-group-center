# Structural shortcuts for the type A BGG computation

Date: 2026-12-13. Conclusions: two rigorous reductions are available. Negative
Hochschild degree forces exactness strictly below the center degree, and the
type A diagram involution identifies dual highest-weight calculations without
changing any of the gradings. No uniform contracting homotopy at the center
degree is claimed.

## 1. Exactness below the center degree

Let \(X=G/B\), \(\widetilde N=T^*X\), and let \(\mathcal E_j^k\) denote the
vector bundle associated to the module implemented by `typeA_normal_form.py`.
Use the weight convention of Lachowska--Qi and Hemelsoet--Voorhaar, so that

\[
\mathcal E_j^k=\left(\operatorname{pr}_*\Lambda^jT\widetilde N\right)^k,
\qquad j=a+b,\quad k=-2a.
\]

### The input theorem and its hypotheses

Bezrukavnikov--Lachowska, *The small quantum group and the Springer resolution*,
Theorem 7, gives the total graded Hochschild identification. The version in our
weight convention is stated in Lachowska--Qi, *The center of small quantum
groups I*, Theorem 2.3; Hemelsoet--Voorhaar, Theorem 2.5 and equation (1), writes
it directly on \(G/B\):

\[
HH^s(u_0)\cong
\bigoplus_{q+j+k=s}H^q(X,\mathcal E_j^k).
\tag{1}
\]

The cited quantum-group hypotheses are: an algebraically closed field of
characteristic zero, a semisimple root system, and an odd order \(\ell\) for
the root of unity, with \(\ell\) greater than the Coxeter number, coprime to the
index of connection, and coprime to 3 for a \(G_2\) factor. For type \(A_{m-1}\)
one can take any odd \(\ell>m\) with \(\gcd(\ell,m)=1\). The geometric modules
\(\mathcal E_j^k\) are independent of \(\ell\); choosing one permissible order
proves the following geometric vanishing without any parameter remaining.

### Vanishing lemma

For the complex flag variety, in all finite homogeneous degrees,

\[
\boxed{H^q\bigl(X,\mathcal E_{a+b}^{-2a}\bigr)=0\quad\text{if }q<a-b.}
\tag{2}
\]

**Proof.** An ordinary algebra placed in degree zero has
\(HH^s(A)=\operatorname{Ext}_{A\otimes A^{op}}^s(A,A)=0\) for \(s<0\).
The group in (2) is a direct summand of the right side of (1) with
\(s=q+(a+b)-2a=q-a+b<0\). Hence it vanishes. Affineness of the vector-bundle
projection identifies the Springer-resolution cohomology with the indicated
cohomology on \(X\). This argument uses the totalized weight grading in (1).
Ordinary unweighted HKR on \(T^*X\), whose degree is \(q+j\), would not alone
give (2). □

This conclusion is independent of the conjecture \(z_0=z_0^G\). It applies to
all highest weights and all Lie types for which the theorem applies. It is a
characteristic-zero assertion; it does not assert exactness of our reduced
integer complexes over every finite field.

### One outgoing differential suffices

Fix a highest weight \(\lambda\) and its sheaf-cohomology BGG complex
\(C^\bullet_\lambda\). Put \(i=a-b\), \(c_q=\dim C^q_\lambda\). By (2),
the rational complex is exact in degrees \(q<i\). Consequently

\[
r_{\rm in}:=\operatorname{rank}_{\mathbb Q}d_{i-1}
=\sum_{q=0}^{i-1}(-1)^{i-1-q}c_q.
\tag{3}
\]

The empty sum is zero when \(i=0\). Thus no incoming matrix is required to
know its characteristic-zero rank. The target outgoing rank is

\[
R_\lambda=c_i-r_{\rm in}.
\tag{4}
\]

Because \(d_i d_{i-1}=0\) over \(\mathbb Q\), one always has
\(\operatorname{rank}_{\mathbb Q}d_i\le R_\lambda\). If a correctly constructed
outgoing BGG matrix has rank \(R_\lambda\) after reduction modulo one prime
avoiding its denominators, then its rational rank is at least \(R_\lambda\)
and hence equals it. This proves \(H^i(C^\bullet_\lambda)=0\).

The needed lattice is supplied by the integral free normal form documented in
`MODULE_NORMAL_FORM.md`. The modular computation need not have the incoming
rank in (3); torsion could change that rank. Formula (3) is used over
\(\mathbb Q\), while the outgoing modular rank is only a lower bound for the
outgoing rational rank. If the modular outgoing rank is smaller than the
target, no conclusion about characteristic-zero nonvanishing follows.

## 2. Diagram symmetry preserves each bidegree

Here is a direct proof in the matrix convention of the code. Let \(G=SL_m\),
take the lower triangular Borel, and let \(J\) be the antidiagonal permutation
matrix. The automorphism

\[
\sigma(g)=J(g^{-1})^{\mathsf t}J^{-1},
\qquad d\sigma(X)=-JX^{\mathsf t}J^{-1}
\tag{5}
\]

is an involution preserving \(B,T,n,u\). On matrix units and simple coroots,

\[
E_{ij}\longmapsto-E_{m+1-j,m+1-i},\qquad
h_i\longmapsto h_{m-i}.
\tag{6}
\]

In particular it sends simple roots \(\alpha_i\) to \(\alpha_{m-i}\), and
preserves the trace pairing. The inclusion \(b\hookrightarrow g\), the adjoint
action, and the identification \(\operatorname{End}(n)=n\otimes u\) all commute
with \(\sigma\). Therefore \(\Delta\) commutes with \(\sigma\), and applying
\(\sigma\) to all tensor factors induces a linear involution on \(E_j^k\)
satisfying

\[
S\rho(x)=\rho(\sigma x)S.
\tag{7}
\]

It preserves the symmetric degree, both exterior degrees, and consequently
\(j,k\). The induced automorphism of \(G/B\) preserves cohomological degree
and gives the same twisted equivariance on each \(H^q(X,\mathcal E_j^k)\).
On weights it acts as

\[
\lambda=(\lambda_1,\ldots,\lambda_m)
\longmapsto(-\lambda_m,\ldots,-\lambda_1)=-w_0\lambda.
\tag{8}
\]

For a finite-dimensional rational \(G\)-representation \(V\) with such an
involution, a highest-weight vector of weight \(\lambda\) is carried to a
highest-weight vector of weight \(-w_0\lambda\): \(\sigma\) preserves the
positive root spaces. Equivalently, twisting \(L_\lambda\) by \(\sigma\)
gives \(L_{-w_0\lambda}\). Hence

\[
\boxed{
\dim\operatorname{Hom}_G\bigl(L_\lambda,H^q(X,\mathcal E_j^k)\bigr)
=
\dim\operatorname{Hom}_G\bigl(L_{-w_0\lambda},H^q(X,\mathcal E_j^k)\bigr).
}
\tag{9}
\]

There is no change of \(q,j,k\), and hence none of \((a,b)\). This is a
diagram-automorphism argument; it uses neither Serre duality nor a switch of
the two center gradings.

### The sl6 b=3 pair

The pair in question is

\[
\omega_2+2\omega_5
\longleftrightarrow
2\omega_1+\omega_4.
\]

Its Dynkin labels are \((0,1,0,0,2)\) and \((2,0,0,1,0)\); its trace-zero
e-coordinates are \((1,1,0,0,0,-2)\) and \((2,0,0,0,-1,-1)\). Thus one
calculation proves the vanishing for both, separately in every bidegree.
The other four nonzero types in the previously found b=3 candidate list are
fixed by this involution: \(\theta\), \(\omega_2+\omega_4\), \(2\omega_3\),
and \(2\theta\). Six candidate types therefore reduce to five computations.

### Compatibility with the actual code

For a normal basis vector \((U,G,M)\), map each root index using (6), sort the
two exterior lists with their signs, sort the symmetric list without a sign,
and multiply by \((-1)^{|U|+|G|+|M|}\). This is an integral signed permutation
matrix realizing \(S\). The Weyl vertices are permuted by
\(w\mapsto w_0ww_0\), preserving Bruhat length and the dot action. Thus the
BGG complexes for the two highest weights are isomorphic, after transporting
their edge normalizations and signs. For the rank argument it is enough to use
(9); there is no need to identify arbitrary independently chosen edge scalars.

`audit_typeA_diagram_symmetry.py` checks this construction over the integers.
For \(sl_6\), \((a,b)=(8,3)\), it verifies 240 exact root-action intertwining
identities and 16 involution identities, with four basis vectors from each of
the four normal-form summands. It also checks all BGG chain dimensions for the
dual pair. At degrees \(q=5,\ldots,10\), both give

\[
(20,261,1005,1183,508,89).
\]

In particular, for this pair at \((8,3)\), the center question is simply
injectivity of the map from dimension 20 to dimension 261.

## 3. What remains for a uniform b=2 argument

The negative-Hochschild-degree lemma proves exactness only for \(q<a-b\).
At \(q=a-b\), equation (1) gives \(HH^0\), where a nontrivial representation
would be precisely the obstruction under investigation. Consequently neither
the lemma nor the diagram symmetry proves uniform adjoint cancellation at
that degree. The adjoint is itself fixed by the diagram involution.

A uniform homotopy would have to give a new identity on the adjoint complex
at the center degree, for example an explicit degree-minus-one operator \(h\)
with \(d h+h d=1\) on the relevant quotient, or a uniform lower bound attaining
(4). The current finite-rank certificates do not by themselves construct such
an operator. The valid immediate reduction is therefore to the single outgoing
map with target rank (4); no rank-uniform contracting homotopy is presently
proved by this note.

## Primary references

1. R. Bezrukavnikov and A. Lachowska, *The small quantum group and the Springer
   resolution*, Theorem 7; assumptions in Section 1.2.
   https://arxiv.org/pdf/math/0609819
2. A. Lachowska and Y. Qi, *The center of small quantum groups I: the principal
   block in type A*, Theorem 2.3 and the preceding root-of-unity assumptions.
   https://arxiv.org/html/1604.07380v3
3. N. Hemelsoet and R. Voorhaar, *On certain Hochschild cohomology groups for
   the small quantum group*, Theorem 2.5, equation (1), and Section 2.3.
   https://arxiv.org/html/2104.05113v1

The diagram-involution proof and rank-reduction argument above are deductions
written out here; their conclusions are not attributed to an unverified
external theorem.
