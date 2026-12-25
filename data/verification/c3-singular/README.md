# Singular blocks in type C₃

We use simple roots $e_1-e_2,e_2-e_3,2e_3$ in that order.
Let $U=L(1,2,1)$ in simple-root coordinates. Its highest weight is
$e_1+e_2$ and it has dimension 14. The table lists all nonempty standard
parabolic subsets. It counts the center of one block for each label.

| J | dim G/P | Center | Invariant | Copies of U |
|---|---:|---:|---:|---:|
| {1} | 8 | 315 | 147 | 12 |
| {2} | 8 | 315 | 147 | 12 |
| {3} | 8 | 189 | 147 | 3 |
| {1,2} | 6 | 105 | 35 | 5 |
| {1,3} | 7 | 105 | 63 | 3 |
| {2,3} | 5 | 21 | 21 | 0 |
| {1,2,3} | 0 | 1 | 1 | 0 |

The [rank data](ranks.json) cover 75 interior calculations before
reflection and 193 candidate-weight records. Including the Hodge edges
and Lefschetz reflections, the seven tables contain 221 entries.

## Method and checks

Assume the parabolic Springer comparison under the hypotheses of
[Lachowska–Qi II](https://arxiv.org/abs/1703.02457), in particular
prime root order $\ell>6$. We use the [parabolic method](../d4-singular/README.md)
with $\mathfrak{sp}_6$ in place of $\mathfrak{so}_8$ and calculate each
subset directly. All 48 signed permutations participate in the BGG
complex. The length distribution of minimal coset representatives gives
the Hodge edge. For every interior position $(a,b)$ with $a+b\le\dim G/P$,
the verifier enumerates candidate weights in degree $a-b$, builds the
two adjacent integral matrices, checks their composition, and eliminates
over the rationals. It checks both the dimensions of the weight-space
bases and the multiplicity inequalities along the Lefschetz chains.

In the split symplectic model, the root matrices for $e_i-e_j$, $e_i+e_j$
and $2e_i$ are respectively $E_{ij}-E_{j+3,i+3}$, $E_{i,j+3}+E_{j,i+3}$
and $E_{i,i+3}$. Use transposes for negative roots. The symmetric
coordinates are dual to the negative nilradical. This convention
retains the structure constants for the two root lengths.

Run `python tools/c3_singular.py` at the repository root. The
[verifier](../../../tools/c3_singular.py) checks the seven singular
tables and recomputes the principal block as a control. The principal
block and $J=\{1,2\}$ retain the original [Hemelsoet–Voorhaar](https://arxiv.org/abs/2104.05113)
data. The independent calculations agree in every entry, including the
locations and multiplicities of all nontrivial constituents.
