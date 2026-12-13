# Integral normal form audit for the type A center module

Date: 2026-12-13. This audit addresses the B-module implementation, independently
of the construction and signs of the BGG maps.

## Result

The old `sl6_targeted_module.py` quotient convention is B-isomorphic to the
standard geometric quotient. The missing cross sign in its Delta insertion
does not invalidate its module. A new, faster implementation
`typeA_normal_form.py` computes the same module using a canonical integral free
basis. Its negative-root action has integer coefficients, so the dimensions of
all its weight spaces are independent of characteristic. This removes possible
bad-prime issues arising from ambient quotient row reduction.

## Definition and integral freeness

Let A=Sym(u_Z), where u_Z is the span of upper matrix units and b_Z is the
lower Borel with the standard simple-coroot Cartan basis. Let n_Z be strictly
lower triangular. The map

    Delta: A tensor b_Z -> A tensor (g_Z direct_sum n_Z)
    Delta(beta) = beta + phi(beta)

uses phi(beta) in u_Z tensor n_Z, given by the adjoint action on n_Z and the
trace-dual off-diagonal bases. Its projection to A tensor b_Z in the g-summand
is the identity. Consequently its cokernel is free over A, with basis given by
the upper g matrix units and the n matrix units. Taking exterior powers of this
free quotient and then the (j,k) homogeneous part proves the integral free basis

    direct_sum_{s=0}^b Sym^s(u_Z) tensor Lambda^{b-s}(u_Z)
                              tensor Lambda^{a+s}(n_Z),
    j=a+b, k=-2a.

This is a decomposition as a free Z-module and a T-module. It is not asserted to
be a direct sum of B-modules. The B-action mixes the summands.

## Sign conventions

Order all g exterior factors before all n exterior factors. On an input with
g-degree r, standard left multiplication by Delta(beta) has the two terms

    g-insertion + (-1)^r phi-insertion.

The old Python code instead uses g-insertion + phi-insertion. Multiply the
ambient component of g-degree r by (-1)^(r*(r-1)/2). This carries every old
relation to a scalar multiple of the standard relation, since the ratio of the
scalars in degrees r+1 and r is (-1)^r. The ambient B-action preserves g-degree,
so this is a B-equivariant isomorphism over Z.

The published bgg-cohomology source also employs an insertion-sign convention
different from standard total-exterior multiplication. Its `_sort_sign` counts
the comparisons first-entry < later-entry; compared to the usual sign for
prepending a factor, this multiplies g-insertion by (-1)^r and n-insertion by
(-1)^(j-1-r). Their relative ratio is (-1)^(j-1), constant for a fixed target
j. Rescaling the g-degree r component by ((-1)^(j-1))^r identifies that quotient
with the old Python convention. Thus the convention comparison does not rely
on numerical dimension matching.

## Normal-form rule and action

Use the old quotient convention to facilitate comparison. Sort full g exterior
basis factors with Borel factors before upper factors. Eliminate the first
Borel factor by

    (U, beta wedge G, M) -> - sum_{n_i,u_i} phi(beta)_{i}
                                      (u_i U, G, n_i wedge M).

This rule has leading coefficient 1 and strictly decreases the number of Borel
g-factors. Equivalently it is the explicit free-cokernel substitution above
transported through the sign isomorphism. It gives a retraction onto the stated
normal basis and annihilates every relation integrally.

For the action of a lower matrix unit x on a normal basis element (U,G,M):

* act by the projected bracket on every symmetric u factor;
* act by the bracket on every n exterior factor;
* act by the full g bracket on every upper g exterior factor;
* if the last bracket lies in b, move it to the first g position and eliminate
  it by the rule above.

The last step creates the extensions between successive s summands. This is
why treating the displayed T-module decomposition as a B-module direct sum
would produce an incorrect BGG calculation.

More explicitly, write a normal vector as
\(p\otimes(g_1\wedge\cdots\wedge g_r)\otimes M\), with all \(g_\ell\in u\).
For \(x\in n\), decompose
\([x,g_\ell]=[x,g_\ell]_u+\beta_\ell\), where \(\beta_\ell\in b\), and
choose trace-dual bases \(f_i\in n\), \(u_i\in u\). Then the action is the
sum of the three ordinary derivation terms (on \(p\), on the projected upper
brackets in the \(g\) wedge, and on \(M\)) together with

\[
 \sum_{\ell=1}^{r}(-1)^\ell\sum_i
   u_i p\otimes
   (g_1\wedge\cdots\wedge\widehat{g_\ell}\wedge\cdots\wedge g_r)
   \otimes([\beta_\ell,f_i]\wedge M).
\]

The sign \((-1)^\ell\) is the sign for moving the new Borel factor past the
\(\ell-1\) preceding upper factors, followed by the minus sign in the
normal-form substitution. This formula has integer coefficients in the
matrix-unit bases; it is exactly `NormalFormE.action_basis`.

The map Delta is B-equivariant: its first component is the inclusion of the
Borel, while its second is the adjoint action map into \(\operatorname{End}(n)
\simeq u\otimes n\), with the coadjoint action on \(u\). Thus the defining
exterior ideal is B-stable. The action on the normal form is therefore a genuine
representation, not an action inferred solely from the finite bracket tests.

## Computational validation completed

Run `python audit_module_normal_form.py` from the project directory.

1. Exhaustive exact integral Lie-bracket checks for all normal basis vectors
   in four sl_3 modules: (a,b)=(0,1),(1,1),(1,2),(2,2). For every vector, check
   [rho(x),rho(y)]=rho([x,y]) for every pair of lower matrix units.
2. For sl_6 at (a,b)=(8,2), make the same checks on fifteen deterministically
   selected basis vectors, five from each s=0,1,2 summand. In total the two
   steps give 4,185 successful exact integral Lie-bracket identities.
3. Select twelve diverse sl_6 target weight spaces. In each, regenerate all
   defining ambient relations with integer coefficients and verify that their
   normal forms are exactly zero over Z.
4. In the same spaces compare all five simple-root actions on every old
   quotient basis vector through the explicit normal-form change of basis.
   All 880 comparisons pass over F_1000003. Weight-space dimensions agree.
5. For the next column b=3, exhaust all 2,562 normal basis vectors of the sl_4
   module (a,b)=(3,3), testing every pair of lower matrix units. All 92,232
   exact integral bracket identities pass. In sl_6 at (a,b)=(8,3), select
   three vectors from each of the four summands s=0,1,2,3. All 2,700 exact
   bracket identities pass. The complete audit records 99,117 exact integral
   bracket identities, alongside the twelve ambient-quotient comparisons.

Machine-readable output is `audit_module_normal_form_result.json`; human-readable
output is `audit_module_normal_form_result.txt`.

The finite tests validate the implementation; the free-cokernel argument is the
reason the construction works uniformly and is characteristic-independent.

## Implication for characteristic-zero BGG certificates

Once correct rational PBW edge maps and compatible BGG signs have been
established, this normal form gives a free chain lattice. Localize Z at the
finitely many denominators of the PBW edge coefficients. At a prime avoiding
those denominators, modular differential ranks are lower bounds for rational
ranks. If the incoming and outgoing modular ranks sum to the dimension of the
middle chain group, rational cohomology in that degree vanishes, provided the
rational maps are known to be the BGG complex. Checking only d^2=0 modulo p
does not by itself establish that final proviso.

## Primary implementation references

https://bgg-cohomology.readthedocs.io/en/latest/_modules/bggcohomology/quantum_center.html

https://bgg-cohomology.readthedocs.io/en/latest/_modules/bggcohomology/la_modules.html

The first reference specifies M, Delta, E, the phi map, and the pure-upper-g
quotient basis. The second specifies the tensor and exterior Lie actions.
