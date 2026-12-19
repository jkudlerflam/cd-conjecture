# All-order momentum relations for the seven-state trimer and eight-state wall

## Result

**[Proved for the leading bands]** Use either of these Hermitian
one-site translation-invariant nearest-neighbour chains with the
literal physical states and schedules of the linked proofs.

* The [seven-state trimer](../d7_fixed_coupling_20261207/CHIRAL.md)
  has mobile markers. In the selected leading band there are
  $2n$ simple Fermi points for every $n\ge1$ in the specified
  open regime. This model differs from the
  [seven-state fixed-wall Majorana chain](../d7_majorana_20261218/README.md).
* The [eight-state wall](../d8_arbitrary_chirality_20261207/analytic.md)
  has $2F$ simple Fermi points, with choices having
  $\liminf F/n\ge 0.47807245\ldots$. Use either termination
  for the band statement and the
  [unit-terminated hypotheses](../d8_uniform_walls_20261207/README.md)
  for fixed-coupling ground-sector selection.

For either family vary the ordinary hopping $w$, express gap
$D$, nonzero data field and ratio of imaginary exchange to
field on an open set of simple roots with nonsingular transfer.
For almost every such choice the following holds for the Fermi
momenta in **cell** units.

1. If fewer than the full $2n$ algebraic roots lie on the
   unit circle, there is **no** nonzero integer relation
   modulo $2\pi$ among the Fermi momenta.
2. If all $2n$ lie on the circle, the relations are precisely
   multiples of the sum of all momenta. That sum is zero
   modulo $2\pi$, forced by the ratio of the two outer
   determinant coefficients.
3. In both cases **every** nonzero number-conserving transfer
   vector is nonresonant. For $d'$ equal to the number of
   independent angles ($2F$ in case 1 and $2n-1$ in case 2),
   almost every choice admits, for every
   $\sigma>d'(d'+1)-1$, a $c>0$ with
   $$
    \operatorname{dist}(a\cdot k,2\pi\mathbb Z)
                \ge c\|a\|_\infty^{-\sigma}
   $$
   for all nonzero integer vectors outside the forced relations.

At any **fixed transcendental** exchange-to-field ratio,
the first two results and the nonresonance in item 3 hold
for almost all remaining controls. This includes a common
choice of ratio arbitrarily close to one at every size.
The metric exponent here is claimed for the variable ratio.
For any prescribed finite list of nonforced relations,
rational parameters avoiding all of them are dense in the
open regimes.

The leading free chiral Virasoro counts remain $n$ and $F$,
respectively. No survival of the arithmetic under an
interacting displacement is asserted. Neither the exact
equal-strength ray nor an interacting fixed-coupling CFT
follows from this proof.

## Algebraic argument

Write $E=\operatorname{diag}(s^j)_{j=0}^{n-1}$ and
$A=E C(s) E$ for a normalized transfer. Write $b$ for the
purely imaginary signed ratio of exchange to field, and
$u$ for the corresponding rescaled real field. With
$J_{j,j+1}=1=-J_{j+1,j}$ the phase polynomial is
$$
      P(z)=\det(z^2 A+zu(I+bJ)+A^T).
$$
A common scaling of transfer and field is immaterial.
All entries in the physical transfer are rational in the
controls by finite matrix inversion. We use the following
inputs from the earlier proofs.

* For the trimer take $s=w^2$ and any sufficiently large
  finite integer $D$. By the [delay calculation](../d7_fixed_coupling_20261207/CHIRAL.md)
  the leading principal minors of $C(0)$ are positive and
  the paired almost-principal minors below differ.
* For the eight-state chain first take the
  [normalized limit at infinite express gap](../d8_arbitrary_chirality_20261207/analytic.md),
  with $s=(w/(2a))^2$, $a=4$. The same minors are positive
  and unequal in the required places by the factorial
  formula there. Use the correspondingly normalized $u$
  as an independent variable **before** taking this limit.
  We return to finite $D$ below.

Define paths $F_0=F_1=1$, $F_l=F_{l-1}+b^2 F_{l-2}$,
$R_l=F_{l-1}/F_l$. Let $M_r(s)$ be the leading minor of
size $r$ of $C(s)$, $M_0=1$, and $p_j(s)=M_{j+1}(s)/M_j(s)$.
For $1\le r<n$ let $\delta_r$ be the difference between
the leading size-$r$ minor of $C(0)$ with its last column
replaced by the next column and the one with its last row
replaced by the next row, divided by $M_r(0)$. Put
$h_r=b\,\delta_r R_{n-r}$ and $h_0=h_n=0$.

For the eigenvalues $\alpha_j(b)$ of $(I+bJ)^{-1} A$ the
[two leading orders](../d8_arbitrary_chirality_20261207/analytic.md)
are
$$
 \alpha_j(b)=s^{2j}p_j(s)R_{n-j}(b)
        [1+s(h_{j+1}-h_j)+O(s^2)] .                             \tag{1}
$$
This calculation uses the two least powers in the complementary
minor sum and applies also to the trimer as derived in the
cited calculation. The roots at each scale are simple because
the scaled limiting characteristic polynomial has exactly
one simple nonzero root. At large $u$ the $2n$ roots are
$$
       z_j^+=-u/\alpha_j(b)\,(1+o(1)),\qquad
       z_j^-=-\alpha_j(-b)/u\,(1+o(1)).                          \tag{2}
$$
These expansions can be differentiated formally. For (2)
scale $z$ by $u$ or $1/u$ and lift the simple nonzero limiting
roots in $1/u$. For (1) lift after scaling the eigenvalue by
$s^{2j}$. All operations here are over the rational function
field of $b$ and the required series extensions.

Consider a vanishing linear combination of logarithmic
differentials with complex constant coefficients,
$$
 \sum_j L_j\,d\log z_j^+ + S_j\,d\log z_j^-=0 .                   \tag{3}
$$
The coefficient of $du/u$ at infinity gives
$\sum_j(L_j-S_j)=0$. Take the $db$ coefficient at order
$u^0$ and then $s^0$. It gives
$$
           \sum_j(S_j-L_j)R'_{n-j}/R_{n-j}=0 .
$$
For $l\ge2$, $R_l$ has a simple pole at
$b=i/(2\cos(\pi/(l+1)))$, and all shorter ratios are finite
and nonzero there by the path eigenvalues. Taking the largest
remaining index and looking at its residue proves
$L_j=S_j$ except possibly the index for $R_1=1$.
Their sum condition gives equality there too.

Now the $ds$ coefficient at orders $u^0,s^0$ in (3) is
$$
          -2\sum_j L_j(h_{j+1}-h_j)
            =-2\sum_{r=1}^{n-1}(L_{r-1}-L_r)h_r .
$$
The real rail factors $p_j(s)$ and all powers of $s$ have
cancelled between the two roots. The $h_r$ are linearly
independent over the constants, since $\delta_r\ne0$ and
the $R_l$ are independent by the same last-pole argument,
ending with the constant $R_1$. Thus **all $2n$ coefficients
are equal**. Conversely the product of all roots is identically
one. For $n=1$ the sum condition already suffices.

## Why this applies on the physical open sets

An identity on any open set of simple roots gives (3) in
a splitting field over the complex parameter functions,
since analytic algebraic germs there realize that field
and derivations extend uniquely in characteristic zero.
Root labels may be permuted on passage to (2), which does
not affect the conclusion. In the eight-state specialization
the leading and constant coefficients are units at $1/D=0$
over the generic normalized parameter field and all limiting
roots are simple by (1) and (2). Lift every root recursively
and take the constant term in $1/D$ of the other logarithmic
derivatives. This transfers any identity to the tested limit.
The trimer can use the same specialization argument at a
sufficiently large finite integer $D$. The control changes
are locally invertible on the physical open sets. The argument
also works for an individual trimer $D$ meeting the stated
minor tests. Consequently an affine real relation among
the circle angles would have equal coefficients after filling
any absent roots with zeros. This proves the asserted functional
independence after omitting one angle if all roots are physical.

For an integer vector of exponents one can hold the ratio
fixed and transcendental. Test a product identically equal
to one using (2). The $u$ powers must cancel, then the $s$
powers must cancel. The leading remaining coefficient is
$\prod_j[p_j(0)R_{n-j}(b)]^{S_j-L_j}$. The $p_j(0)$ are
nonzero rational numbers at the specializations used above.
Equality to one at a transcendental value implies a rational
function identity, giving $S_j=L_j$ by poles and the sum
condition. The order-$s$ coefficient is now the final displayed
linear combination of $h_r$. It too has rational coefficients,
so its vanishing at the chosen $b$ forces the same identity
as before. The specialization and lifting only require
simplicity at generic $s,u$, which still follows from the
distinct orders of $s$. This proves absence of any nonforced
identity on the fixed ray.

Finally use real analyticity on simple-root charts. Each
nonforced resonance has measure zero and empty interior.
For the variable ratio, apply the
[derivative and sublevel proof](../d7_all_even_20261218/PROOF.md#polynomial-lower-bounds-for-almost-all-controls)
to $1$ and the $d'$ independent angles. It gives the stated
exponent for integer vectors on that list. If all roots are
physical, subtract the coefficient of the omitted root from
every entry. The phase modulo $2\pi$ is unchanged and the
sup norm grows by at most two. This proves the full estimate.
Number conservation requires $\sum a_i=0$, so no nonzero
multiple of the forced vector is allowed.

Analytic proof by Codex (GPT-6), 2026-12-19. It extends the
earlier pair-product tests to general relations. No independent
review or new numerical assumption.
