# Five mixed-band Fermi pairs near the carrier pole

December 7. The original seven-state bond has an eight-bit member with
six simple crossings in ordered band 5 and four in band 6. There are five
velocities of each sign. All 55 unordered pair products, including
repetitions, are distinct. The limiting carrier also gives an obstruction
to six pairs with bounded controls. At seven bits this holds with all
six real quadratures free. At eight bits the obstruction established
here allows any bounded data fields and imaginary swaps when both real
swap components tend to zero.

| Exact finite input | Carrier gap | Minimum absolute slope above | Minimum pair-product chord above |
|---|---:|---:|---:|
| [Faster member](near_pole_five.json) | $8.96928\times10^{-11}$ | $6.3422265\times10^{-10}$ | .0033435772 |
| [Wider-gap member](raised_gap_five.json) | $1.74097\times10^{-8}$ | $3.3378713\times10^{-11}$ | .0083276180 |

**[Proved by interval calculation, independently checked.]** The slopes
use cell momentum and energy units $\tau=\lambda^2 g^2w_0^2$. The cells
have nine physical sites. Both rows use the unbiased clock, signed
conversion, opposite ports, common real walk and two original exchange
supports. The physical field coefficients are $\tau(\mu+\eta)$ and
$\tau\mu$. In the faster member the ratio among their magnitudes and
the two swap magnitudes is about 2.221. Resolving the swaps into their nonzero
real Hermitian quadratures gives $4.724\times10^7$. The carrier gap and
microscopic walk, conversion and port scales enter separately. The
putative central charge concerns an interacting unitary compact infrared
theory and requires additional matching. [Literal rule table](../../d7_larger_n_20261129/LITERAL_MEMBERS.md) ·
[Independent eight-bit certificates](../audit/)

## Determinant at the finite-path pole

**[Proved.]** Fix the bit count and write $a=2\cos(\pi/(n+2))+\delta$
with $\delta>0$. Ordered by spectral index $u$, let $e_u$ and $v_u$
be the path eigenvalues and real normalized eigenvectors, with $e_0$
largest. Define the residue $d_{u r}=v_u(0)v_u(r)$,
$a_{u r}=d_{u r}^2$ and
$b_{u r}=2d_{u r}\sum_{v\ne u}d_{v r}/(e_u-e_v)$.
The temporal kernel for the reflected carrier has terms
$(a_{ur}t+b_{ur})e^{e_ut}$. Its Gram uses denominator
$h=2a-e_u-e_v$, with the three integrated terms
$2a_{ur}a_{vs}/h^3+(a_{ur}b_{vs}+b_{ur}a_{vs})/h^2+
b_{ur}b_{vs}/h$. The physical transfer is minus this Gram evaluated
at $r=n-i,s=j$. All contributions other than $(u,v)=(0,0)$ give a
regular matrix $T_0(\delta)$ analytic at $\delta=0$. [Physical resolvent and Gram identity](../../d7_all_n_20261129/transfer/README.md)

Use columns $A_i=a_{0i}=a_{0,n-i}$,
$(B_L)_i=b_{0,n-i}$, $(B_R)_i=b_{0i}$ and the $n\times3$ matrix
$C=[A,B_L,B_R]$. Write
$\Lambda=\operatorname{diag}(\delta^{-3/2},\delta^{-1/2},\delta^{-1/2})$.
The singular transfer term is $C\Lambda K\Lambda C^t$, where

$$
 K=\begin{pmatrix}-1/4&0&-1/4\\-1/4&0&-1/2\\0&0&0\end{pmatrix},
 \qquad \det(zK+z^{-1}K^t)=(z+z^{-1})/32.
$$

This uses the two divergent transfer directions found on November 29.
The Hermitian symbol sees three columns since $B_L$ and $B_R$ differ.
At $n=7,8$ the minor of $C$ in zero-based rows $2,4,6$ is strictly
positive by interval evaluation. [Earlier singular-value calculation](../../d7_all_n_20261129/transfer/POLE_AND_MINORS.md) ·
[Enclosed minors](pole_exclusion.json)

Let $Q$ be an orthonormal basis of $\ker C^t$ and $H(z)=M+zT+z^{-1}T^t$.
For every bounded convergent sequence of physical weak controls, as
$\delta\downarrow0$,

$$
 \delta^5\det H(z)\ \longrightarrow \frac{\det(C^tC)}{32}(z+z^{-1})
 \det\!\left[Q^t(M_*+zT_0(0)+z^{-1}T_0(0)^t)Q\right].
$$

Here $M_*$ is the limiting physical onsite matrix. To verify the limit,
start an orthogonal basis with an upper-triangular QR factor of $C$.
Multiply its first three rows and columns by $\Lambda^{-1}$,
leaving the other coordinates alone. The determinant gains
$\delta^5$. Contributions from the regular matrix to the first three
rows or columns tend to zero. The rescaled singular block has determinant
$\det(C^tC)\det(zK+z^{-1}K^t)$ because the intervening rescaling
of the triangular factor is a similarity. The lower block tends to
the displayed compression, so convergence holds coefficient by
coefficient and uniformly on annuli around the unit circle. The exact
gap-zero symbol serves only in this limiting argument.

The extra factor forces a reciprocal pair at $k=\pm\pi/2$ in the limit.
If the compressed determinant has four simple reciprocal pairs disjoint
from those momenta, all five pairs persist at sufficiently small positive
gap. For complex Hermitian controls this follows by the same sign changes
on disjoint momentum intervals. The exact finite-gap counts and pair
separations in the table use the literal positive-gap members.

## Moving the fifth pair away from the pole

**[Numerical search.]** On the compressed five-band symbol, prescribing
the four cosine zeros of $T_4$ uses the four real physical controls.
The projective solver found two reciprocal solutions. Their remaining
compressed cosines are $+110965$ and $-451410$ to six significant
figures. Each solution thus contributes four compressed pairs to the
forced pole pair. A complementary search cancelled the four highest
adjustable real harmonics of the compression. In that restricted system
all five compressed pairs require $|F_0/F_5|<2$. Three rotated Sylvester
pencils each found the same two solutions, whose ratios were about
$-3.0192\times10^{11}$ and $6.6559\times10^{9}$. No completeness
claim is made for the floating polynomial intersections.

To increase the positive gap, we refit the physical real controls at
four fixed cosines while varying $\delta$. The fifth cosine reaches
$-1$ on the positive-residual compressed branch. The table records that
contact and the largest sampled gap reached by continuing in $\mu$
past the turning point of $\delta$. The remaining cosine of smallest
modulus there is already far outside $[-1,1]$.

| Prescribed cosines | Gap at fifth-pair contact | Largest sampled gap | Smallest remaining cosine modulus at that sample |
|---|---:|---:|---:|
| Four $T_4$ zeros | $4.790\times10^{-9}$ | $1.276\times10^{-6}$ | 652 |
| $-.98,-.83,.83,.98$ | $2.535\times10^{-8}$ | $6.683\times10^{-6}$ | 605 |
| $-.995,-.96,.95,.995$ | $3.460\times10^{-8}$ | $9.082\times10^{-6}$ | 575 |

The second row gives the rounded wider-gap member before contact. Across
the three continued paths, 246 samples in the common-field coordinate
lay beyond the first fifth-pair contact. The smallest remaining cosine
modulus there exceeded 6.75. On the other compressed branch, refitting
the $T_4$ zeros moved the extra physical cosine to $+1$ already at
$\delta\simeq9.356\times10^{-11}$. This identifies the loss of the
fifth pair in these continuations. Other positive-gap paths, other
target nodes, and general complex exchanges are open. [Reproducible
branch data](lift.json) · [Search and physical checks](lift.py)

## Why both fields and imaginary swaps cannot give six near the pole

**[Proved by interval calculation, independently checked.]** At $n=7$ the
compressed determinant has Laurent degree four, since its highest
coefficient is the nonzero determinant of the compressed hopping.
The full limiting degree is five for all physical weak controls. It has
at most ten zeros on the circle, counted with multiplicity. Twelve
finite-gap zeros for a bounded sequence of controls approaching the pole
would converge along a subsequence to twelve limiting zeros counted with
multiplicity, by the argument principle on disjoint disks. This rules out
six pairs on every compact set of controls at all sufficiently small gaps.

At $n=8$ the compression has degree five. Suppose first that both
swaps are purely imaginary. Write its projected onsite as $F+iS$,
where $F$ contains the physical fields and $S$ the two real skew
swap generators. Use any full-rank real basis of $\ker C^t$ for all
four matrices. Changing this basis multiplies the determinant of the
symbol by the same constant as $\det T_c$, with $T_c$ the compressed
regular hopping. In the rotated coordinate $z=iw$, divide the monic
degree-ten Bloch polynomial by $w^{10}$. Its leading coefficients obey

$$
 \det(I+w^{-1}X+w^{-2}Y)=1+c_1w^{-1}+c_2w^{-2}+c_3w^{-3}+\cdots,
 \quad X=T_c^{-1}(S-iF),\quad Y=-T_c^{-1}T_c^t .
$$

All ten unit roots require $|c_1|\le10, |c_2|\le45, |c_3|\le120$ by
the elementary symmetric functions. Set
$\sigma=10^5\operatorname{Im}\kappa_L$, $\phi=10^5\eta$ and
$c_1=l-im$. The nonzero trace slopes of the RR swap and common field
make these four coordinates invertible. The two parts of $c_2$ are
approximately

$$
\begin{aligned}
 \operatorname{Re}c_2={}&-104264.53+3684.304\sigma^2+6.16114\sigma l
 -.0186163l^2-501.560\phi^2-.578381\phi m+.0231921m^2,\\
 \operatorname{Im}c_2={}&2618.376\sigma\phi+2.35659\sigma m+
 2.53589l\phi+.0344931lm .
\end{aligned}
$$

The proof uses outward enclosures. Both $|l|$ and $|m|$ are at most
ten. For $|\sigma|\le5$, maximizing the negative quadratic in $\phi$
over the full line would give $\operatorname{Re}c_2<-45$. The imaginary
part now gives $|\phi|<.013$ by putting the term $2618.376\sigma\phi$
on one side and dividing by $|\sigma|>5$. The real part then forces
$|\sigma|<6$. On this strip the term linear in $\sigma$ in
$\operatorname{Re}c_3$ has magnitude greater than $101270|\sigma|$.
Subtracting absolute upper bounds for its other eleven linear and cubic
terms gives $|\operatorname{Re}c_3|>407000$. Thus the compressed symbol
has at most eight unit roots counting multiplicity. Off-circle roots pair
under $w\mapsto1/\overline{w}$.

The full limit gains two roots from $z+z^{-1}$, yielding at most ten.
The same compactness argument gives a positive, unspecified gap interval
for each compact set of these four physical controls. It also allows the
real swap quadratures to tend to zero along the sequence. Mixed swaps with
nonvanishing real parts, unbounded controls and other mass regimes remain
open. The dedicated auditor independently obtained $|\operatorname{Re}c_3|>
452925$ using the full two-walk grid Laurent series and a different
nullspace basis. [Author's Arb checker](pole_exclusion.py) ·
[Coefficient enclosures](pole_exclusion.json) · [Independent audit](../audit/pole_limit.json)

## Reproduction

From this folder, run the following with Python, NumPy, SciPy and
python-flint 0.9. The first script computes the limiting obstruction
directly with Arb. The second uses the finite gap and physical
control profiles to reproduce the continuation diagnostics in about two
seconds on the research Mac. The interval proof takes under one second. Fresh
worker `/root/eight_flows07` derived the reduction and found the
inputs. Fresh auditor `/root/eight_audit07` independently recomputed
the determinant, physical slopes and the pole obstruction.
Both launches used GPT-6.2 Astra with max reasoning.

```sh
python pole_exclusion.py --output /tmp/d7-pole-exclusion.json
python lift.py --output /tmp/d7-pole-lift.json
```
