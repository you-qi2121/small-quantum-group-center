# Exact Bruhat-square certification from PBW leading terms

Date: 2026-12-13. This is an optional characteristic-zero alternative to
expanding the complete products in every Bruhat square. It is valid only
after the individual edge maps have been certified as Verma-module maps.

## Algebraic fact

Fix an ordered basis f_1,...,f_N of the negative nilpotent Lie algebra and
the corresponding ordered PBW monomials. Order them first by total PBW length,
then lexicographically by their exponent vectors. This is a multiplicative
monomial order. Since commutators lower total PBW length, for nonzero
polynomials P,Q in U(n) one has

\[
\operatorname{LM}(PQ)=\operatorname{LM}(P)\operatorname{LM}(Q),
\qquad
\operatorname{LC}(PQ)=\operatorname{LC}(P)\operatorname{LC}(Q).
\]

Here the product of leading monomials means adding their exponent vectors.
The coefficient is one when two ordered PBW monomials are multiplied at top
filtration degree, because the associated graded algebra is Sym(n).
In particular U(n) has no zero divisors.

This also proves the exact leading-term division algorithm: if R=KX or R=XK
with nonzero K, the leading monomial and coefficient of X are determined by
those of R and K. Subtract the corresponding exact left or right product and
repeat in decreasing monomial order. If the polynomial quotient exists, the
algorithm recovers it uniquely. Check the complete final product against R.

## Square-certification theorem

Consider a Bruhat diamond in a characteristic-zero BGG resolution. Suppose
the four edge maps have each been exactly verified to be the correct nonzero
homomorphism between their endpoint Verma modules. For example, one may
verify the precise target weight and all raising-operator annihilation
equations, using the correct anti-automorphism convention for the operator
polynomials.

The two compositions around the diamond are nonzero. They are homomorphisms
between the same two Verma modules. The standard uniqueness theorem
dim Hom(M(mu),M(lambda))<=1 therefore implies that the two compositions are
proportional by a nonzero scalar.

A source for this input, including injectivity of nonzero Verma maps, is
Hemelsoet--Voorhaar, *A computer algorithm for the BGG resolution*,
[arXiv:1911.00871, Proposition 2.1](https://arxiv.org/pdf/1911.00871), PDF page 3.

If their PBW leading exponent vectors and leading coefficients coincide,
the scalar of proportionality is one. Hence the complete polynomial products
are equal, without needing to expand all their lower terms. Leading exponents
and coefficients of the two products are computed by the algebraic fact
above. If an anti-automorphism relates the stored action operators to the
actual Verma-map polynomials, apply the same fixed convention to both paths;
equality is preserved by that bijection.

## Required certificate contents

A certificate using this theorem must establish:

1. Every used edge has the correct weight and is a nonzero Verma homomorphism,
   checked exactly over the rationals, including the map/action convention.
2. For every required diamond, the two path products have equal leading
   exponent vectors and equal leading coefficients.
3. The separately assigned BGG signs make every diamond anticommute.

Together these imply the signed differential squares to zero in characteristic
zero. Arbitrary polynomial products with equal leading terms need not be equal:
the one-dimensional Verma Hom theorem and the independent edge checks are
essential. This does not certify quotient-module actions or characteristic-p
specialization by itself; those remain separate parts of a matrix certificate.
