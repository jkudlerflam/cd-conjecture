# Deleting a physical field or exchange at seven bits

**[Proved by interval computation, original leading symbol.]** Set the carrier mass to the exact decimal 1.88619. Use the original unbiased seven-bit clock, both equal carrier walks and the December 3 antisymmetric port. Write the real weak coefficients in physical order, in units of $\tau$,

$$
(u_L,u_R,\operatorname{Re}\kappa_L,\operatorname{Re}\kappa_R)
=(0.0553056127,-0.3150136966,0.02748936598,-0.2000937834).
$$

Here $u_R=\mu$ and $u_L=\mu+\eta$. Each of the following regions excludes ten unit-circle zeros of the leading Bloch determinant, counting multiplicity.

| Physical support set to zero | Other permitted couplings |
|---|---|
| Either whole exchange, $\kappa_L=0$ or $\kappa_R=0$ | The surviving exchange takes **any complex value**. Both physical fields vary independently by $\pm0.005$ from the displayed pair. |
| Either field, $u_L=0$ or $u_R=0$ | The three surviving real coefficients vary independently by $\pm0.001$ from the displayed values. Both imaginary exchanges take arbitrary real values. |

Thus recovering five leading pairs with one whole swap removed requires a displacement greater than 0.005 in at least one physical field at this mass, irrespective of how the remaining swap is retuned. Removing either field requires a displacement greater than 0.001 in at least one of the other three real coefficients. The global feasibility of any deleted support after larger retuning is open. [Full-plane swap exclusion](deleted_swap_free_plane.json) · [All four direct deletion faces](deletion_faces.json)

## Ten-unit-root condition

Write $F_q$ for the Laurent coefficients of $\det(M+zT+z^{-1}T^t)$, so $F_{-q}=\overline{F_q}$. The physical-grid determinant certifies $F_7=\det T\ne0$. The degree-fourteen polynomial $P=z^7\det(H)/F_7$ is monic and self-inversive. Its zeros are invariant under conjugate inversion, including multiplicities. If at least ten zeros are on the circle, select ten of them. Every selected unit zero is its own conjugate inverse, so the remaining monic quartic is still self-inversive. Write $r_1,\ldots,r_4$ for the coefficients of the residual quartic read down from the leading term. Then $|r_4|=1$ and $|r_3|=|r_1|$.

Let $A_j=F_{7-j}/F_7$. Write $e_i$ for the elementary symmetric functions of the selected unit roots. Comparing coefficients in the product gives

$$
r_1=A_1+e_1,\qquad r_2=A_2+e_1 A_1+e_1^2-e_2 .
$$

The polynomial $e_1^2-e_2$ is the sum of the 55 monomials with weakly ordered index pairs. Hence $|r_1|\le |A_1|+10$ and $|r_2|\le |A_2|+10|A_1|+55$. For $j=3,\ldots,7$, put $b_i=\binom{10}{j-i}$, taking out-of-range entries to be zero. The absolute coefficient bounds on the selected degree-ten factor yield

$$
|F_{7-j}|\le
b_2|F_5|+(b_1+b_3+10b_2)|F_6|
+\big[b_0+b_4+10(b_1+b_3)+55b_2\big]|F_7|.
$$

Violation of any one of these five inequalities excludes ten unit roots. The December 3 exclusion of twelve roots uses a degree-two residual factor. Its conclusion alone permits five pairs.

## Finite cover

The code computes $T$ from the physical $64\times64$ two-carrier grid. A signed column-subset expansion of the $7\times7$ determinant gives every $F_q$ as a polynomial in the six real controls. Its degree is at most $7-q$ for $q\ge0$. The two skew-symmetric swap generators carry an explicit factor $i$. Their total degree determines whether the corresponding term contributes to the real or imaginary part. The code checks both sides of the Laurent conjugation identity for every coefficient and compares the reconstructed determinant with three direct grid-based evaluations at unequal real fields and complex swaps.

For a bounded real coefficient, expand its monomials around the exact center of the specified interval. The triangle inequality bounds the contribution of every nonconstant centered monomial uniformly. Keep separate coefficient intervals for each monomial in the unbounded controls. In those controls $x=(x_1,\ldots,x_k)$, take $U=\max(1,\max_i|x_i|)$, $h=1/U$ and coordinates $x_i/U$. The rescaled harmonic $h^{7-q}F_q$ extends polynomially to the closed chart, including $h=0$. Its necessary upper bound uses $h^{5-q}|h^2F_5|$, $h^{6-q}|hF_6|$ and $h^{7-q}|F_7|$ with the preceding three multipliers. One central chart and the charts with one dominant coordinate cover every finite real tuple. Simultaneous conjugation permits choosing the sign of a dominant imaginary coordinate. A dominant real coordinate requires both signs.

Dyadic subdivision proves strict inequality failure over each accepted joint box using 256-bit outward-rounded Arb coefficients and evaluations. For the full-plane swap statement the left deletion uses 121 field rectangles and 290,284 joint leaves. The right deletion uses six field rectangles and 14,560 joint leaves. All terminal dyadic volume fractions sum to one in each of the field and projective covers. An independent calculation for $\kappa_R=0$, $|\delta u_L|,|\delta u_R|,|\delta\operatorname{Re}\kappa_L|\le0.001$ and arbitrary $\operatorname{Im}\kappa_L$ uses the rational carrier recurrence and the fourth harmonic alone. On all 21 projective subintervals its necessary ceiling is below 0.011401 times the actual magnitude. [Independent trace calculation](../audit/deleted_rr.py) · [Results](../audit/deleted_rr.json)

## Tying real amplitudes and retuning the remaining controls

**[Proved by interval computation.]** For each row below, replace the indicated pair by the values in the table and keep the other two real center values from December 3. In each case ten unit roots are excluded even if all four real coefficients vary independently by $\pm0.001$ and the two imaginary swaps take arbitrary values. The chosen equal or opposite pair minimizes the maximum displacement of its two real coordinates from their original values.

| Pair | Equal center | Opposite center |
|---|---|---|
| Physical fields $(u_L,u_R)$ | $(-0.12985404195,-0.12985404195)$ | $(0.18515965465,-0.18515965465)$ |
| Real swaps $(\operatorname{Re}\kappa_L,\operatorname{Re}\kappa_R)$ | $(-0.08630220871,-0.08630220871)$ | $(0.11379157469,-0.11379157469)$ |

The same five-mode exclusion holds if all four real coefficients independently have absolute value at most $10^{-6}$ and both imaginary exchanges are arbitrary. This rules out a five-pair perturbation in that width of the zero-field, purely imaginary-swap family at this mass. Different equal or opposite field values and larger real backgrounds remain open. [All five phase-plane covers](tied_backgrounds.json)

**[Numerical branch search, checked literal root counts.]** To test wider retunings, we imposed each whole deletion and each field tie in the real reciprocal subspace. The three free real parameters were fitted to give the three distinct roots of $T_3(x)$, $x=\cos k$. At these cosines the required harmonic equations are $F_0=2F_6$, $F_1=F_5+F_7$, $F_2=F_4$. The degree-four quotient by $T_3$ has Chebyshev coefficients $(2F_3,4F_4,4F_5,4F_6,4F_7)$. Further real roots in $(-1,1)$ would give additional pairs.

For each of six constraints, the fitter tried 256 seeded random or perturbed starts and one direct projection of the original real coefficients. The seed is 761209. Newton refinement at 256 bits returned 24 distinct reciprocal inputs up to the simultaneous-sign symmetry, comprising seven with $u_L=0$, three with $u_R=0$, four with $\kappa_R=0$, four with equal fields and six with opposite fields. The $\kappa_L=0$ searches yielded no converged refit. Across the 24 refits the closest additional real quotient cosine had $|x|=35.90$ to two decimals. Every 36-significant-digit rounded input has **exactly six** simple Fermi points under direct interval root isolation. These samples do not exhaust the equations' solutions or the phase choices at distant parameter values. [Refits and point checks](reciprocal_refits.json)

Reproduce the covers from this directory with Python and python-flint 0.9.0. The numerical refit also uses NumPy and SciPy.

```sh
python deletion.py --radius 0.001 --output /tmp/deletion_faces.json
python free_swap.py --radius 0.005 --output /tmp/deleted_swap_free_plane.json
python backgrounds.py --output /tmp/tied_backgrounds.json
python reciprocal.py --starts 256 --output /tmp/reciprocal_refits.json
```

OpenAI Codex, GPT-6.2 Astra Max, derived the deletion criterion and implemented these covers. A separate GPT-6.2 Astra Max auditor independently derived the quartic inequality and reproduced the specified right-swap deletion subregion. The results concern the finite seven-bit leading symbol. Higher-order infrared matching remains open.
