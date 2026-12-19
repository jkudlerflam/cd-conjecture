# An intermediate interval slope of two thirds on three states

**[Proved, with the verified band inputs.]** Use
[the same lower cubic point](CUBIC.md) of the original
nearest-neighbour qutrit bond. Take $t\downarrow0$
and $1\ll\ell$. For the physical interval of $5\ell$
sites in a translation-invariant compatible ground limit,
$$
 S(5\ell)=\frac13\log\ell+
        \frac13\log\frac{1+\ell\sqrt t}{1+\ell t}
        +o(\log\ell),\qquad \ell t^{3/2}\to0 .                   \tag{22}
$$
Take natural logarithms. On $5J$ sites assume an invariant
state with energy at most $Jt^4\varepsilon$ above the
unrestricted minimum and require
$$
 \ell\big(t^{3/2}+1/J+
        \min(\varepsilon^{1/4},\sqrt{\varepsilon/t})\big)\to0 .
$$
For Gibbs states use $\min(u^{1/3},u/t)$ in place of
the last minimum, with $u=T/t^4$. Thermodynamic limits
can be taken first.

More precisely for $\ell_i=\lfloor t^{-\alpha_i}\rfloor$
with $1/2<\alpha_1<\alpha_2<1$, in the **same** ground
state at each $t$,
$$
 \lim_{t\downarrow0}
 \frac{S(5\ell_2)-S(5\ell_1)}{\log(\ell_2/\ell_1)}=\frac23 .
$$
For two exponents inside $(0,1/2)$ or inside $(1,3/2)$
this limit is $1/3$. These are differences over widening
logarithmic ranges. The full expression has an additive
term depending on $t$. Inferring a microscopic Virasoro
charge of two from the intermediate slope would be
unjustified. The middle range sees the new roots and
still counts two pairs which are about to gap.

## Three resolutions of the sea

Use any of the Wick references $Y_t$ in
[the physical comparison](CUBIC_THERMAL.md). Denote
its doubled negative projection by $P_t$ and the
projection of the original fourth-order symbol by $P$.
At the cubic endpoint $P$ has rank one off $0,\pi$.
At both endpoints the signed eigenvectors have smooth
one-sided continuations by factoring out $\sin k$.
The remaining Hermitian matrix has distinct eigenvalues
there. At zero both the linear and the cubic eigenvalue
change sign and the limiting negative directions are
complementary. At $\pi$ the same statement holds
with two linear eigenvalues. Thus both jumps have
multiplicity two.

Write $r_1(t)<r_2(t)$ for the positive roots of the
**actual** corrected symbol near zero as found in (17).
Define a projection $P_m$ by replacing $P$ with zero
on $(r_1,r_2)$ and with the identity on $(-r_2,-r_1)$.
Here the corrected determinant is positive and the
trace has the sign of $k$, so this agrees with $P_t$
on those two intervals. Elsewhere $P_t$ has rank
one, with a gap between its eigenvalues in the
underlying Hamiltonian at least
$c(t+\operatorname{dist}(k,\{0,\pi\}))$. On the
endpoint arcs this follows by the nonzero imaginary
mass for distances $O(t)$ and by linear separation
of the eigenvalues of $h_0$ outside sufficiently
large multiples of $t$. On the compact remainder
use the nonzero opposite signs. Thus
$$
 \int\|P_m-P\|_{\rm HS}^2\,dk=O(\sqrt t),\qquad
 \int\|P_t-P_m\|_{\rm HS}^2\,dk=O(t).
$$
Indeed for the second difference use
$\min(1,Ct/\operatorname{dist}(k,\{0,\pi\}))$
up to a constant on the rank-one pieces, by the
separation between the two eigenvectors. Separating
the slow eigenvalue from energy zero is unnecessary
once its sign is fixed.

## Counting the jumps

Apply the [boundary moment argument](../majorana_even_20261219/TWO_SCALES.md#boundary-moments)
to $P_t$. All three projections have uniformly bounded
variation by the [algebraic estimate](../majorana_even_20261219/MOVING.md#two-automatic-variation-bounds)
or their explicit construction. At either interval
end split the square up to $\lfloor\ell/2\rfloor$
at $\lfloor t^{-1/2}\rfloor$ and $\lfloor t^{-1}\rfloor$,
truncating when necessary. Discarded rectangles have
bounded squared Hilbert-Schmidt norm. On the first
square use $P$, on the second use $P_m$ and on the
third retain $P_t$. Parseval and the number of
entries at any fixed displacement make the first
two replacements cost $O(1)$ in squared norm by the
preceding integral bounds.

For $P,P_m$ the piecewise derivative and its variation
are bounded, so away from Fourier index zero the
jump sum has error $O(j^{-2})$. On the smooth pieces
of $P_t$ its derivative is $O(1/t)$ by separation
and its derivative variation is $O(1/t)$ by the
same algebraic estimate. Thus the last sum costs
$O(1/(t j^2))$ in each entry. The combined squared
errors stay bounded because the last square starts
at order $1/t$. In each square the separation
between distinct jump momenta times the smallest
index is bounded below. The mixed products in
each moment are therefore $o(\log\ell)$ by the same
geometric summation as in the linked argument.

The three multiplicities are respectively
* four, from the two jumps of $P$,
* eight, with four additional simple jumps in $P_m$,
* four, from the four actual zeros of $Y_t$ alone.

Each jump is rank one or the difference of complementary
rank-one projections on a two-dimensional space, so
the trace of every positive even power is the stated
multiplicity. The [scalar moments and entropy approximation](../majorana_even_20261219/TWO_SCALES.md#the-scalar-calculation)
give $1/6$ per multiplicity per unit logarithmic length
for the doubled problem. Halve for Majoranas. Thus the
base contribution is $\tfrac13\log\ell$ and the
middle square adds
$\tfrac13\log((1+\ell\sqrt t)/(1+\ell t))$ up to
bounded endpoint choices and the $o(\log\ell)$ error.
## Physical state transfer

The [record sampling argument](PHYSICAL.md#physical-entropy)
applied to the order-eight comparison gives mean
uncovered fraction $O(t^4(\varepsilon+t^5))$ and joined
spin energy density at most $C(\varepsilon+t^5)$ above
the minimum of $K_t$. Indeed one uses the minimum of
the very same spin ring after the join and in a perfect
trial. The translation averaging error on a sample is
$O((1+\ell)t^9)$ in local norm by the
[order-eight construction](SIXTH.md#which-coefficients-to-keep).
Its entropy cost and the record sampling error are
$o(1)$ since $\ell^2 t^4\to0$. The gates, end cells,
record origins and parity averages cost $O(1)$ in
entropy.

By [(28) and (30)](../majorana_even_20261219/CUBIC.md)
the resulting invariant spin state's $Y_t$ excitation
density times $\ell$ tends to zero. For Gibbs states
use (31) at $2u$ in the physical trace inequalities
as in the [thermal proof](CUBIC_THERMAL.md), adding
$O(t^5+u e^{-c/T})$ to the bound on $\varepsilon$.
Use $u/J\le C(u^{4/3}+J^{-4})$ or
$u/J\le C(u^2/t+t/J^2)$ according to which free
estimate is smaller. Taking the better of the two
occupation estimates for each summand gives the
stated Gibbs condition. Finally use the [spin interval
argument](../majorana_even_20261219/LIMITS.md#spin-entropy)
directly with $Y_t$ as reference. The only inputs
are this small occupation on the interval, the
uniform variation giving $O(\ell/J)$ error of the
mesh restriction and the $O(\log(2\ell))$ boundary
trace norm. All three hold here. This proves (22).

Codex GPT-6, 2026-12-19. No independent review.
