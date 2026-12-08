# A translation-order test for the seven-state trimer

December 7, 2026. **[Proved and checked.]** In the **unrestricted
microscopic ground state** at fixed couplings, a positive density of
three consecutive markers immediately followed by data is unavoidable.
A sector at a different, finitely separated physical momentum lies
within $O_n(t^{28}/L)$ of the absolute ground energy on all sufficiently
long compatible rings. A translation-broken crystal and a homogeneous
gapless liquid can both produce this low-energy signal.
[Charge selection and unconditional momentum bound](FILLING.md) ·
[Packet ground-energy comparison](../d7_fixed_coupling_20261207/ENERGY.md)

One tied imaginary exchange gives an arbitrary number of separated
leading modes. A concrete 32-bit member has 32 right-movers and 32
left-movers, and every one of its 2,080 unordered sums is distinct.
[All-size theorem](../d7_fixed_coupling_20261207/CHIRAL.md) ·
[32-channel proof and physical coefficient rule](SIMPLE_BAND.md)

**[Proved.]** The leading trimer code has $p=n+3$
distinguishable translated patterns. A single-site density detects all $p$
origins for every $n\ge1$. At fixed microscopic couplings, in the target
material-charge sector, a twist produces low-energy states at
$p/\gcd(p,3)$ different momenta. One can bound their excitation energies
by a constant times $t^{22}/L$. Whether the material density actually
orders at fixed $t>0$, and whether all $n$ channels survive within each
vacuum, are separate open questions. [Physical Hamiltonian and finite-ring theorem](../d7_wall_compression_20261207/TRIMER.md)

## The observable that distinguishes the origins

On physical site $j$ let $m_j$ be the projector onto the five letters
$W,A,B,X_A,X_B$. On a headless target word its values repeat
$1110^n$. On a compatible ring define

$$
 Q=2\pi/p,\qquad B_Q=L^{-1}\sum_{j=0}^{L-1}e^{iQj}m_j .
$$

On the entire payload space of origin $r$, $B_Q$ acts by the scalar
$e^{iQr}(1+e^{iQ}+e^{2iQ})/p$. Its magnitude is

$$
 A_p=\frac{\sin(3\pi/p)}{p\sin(\pi/p)}>0 .
$$

The $p$ phases differ even when three divides $p$. Every state supported
on the sum of the selected origins has $\langle B_Q^\dagger B_Q\rangle
=A_p^2$, irrespective of the payload state or coherence between
origins. A translation eigenstate has $\langle B_Q\rangle=0$.
The finite-ring weak-coupling result gives this Bragg weight in the
order $t\downarrow0$ at fixed sufficiently long compatible $L$, followed
by $L\to\infty$. The value is independent of $L$ in the leading code.
[Finite-ring spacing comparison](../d7_wall_compression_20261207/wall_device/SELECTOR_AUDIT.md)

To test the **physical** order, fix the couplings, then extrapolate
$\langle B_Q^\dagger B_Q\rangle$ along compatible rings as $L\to\infty$.
Alternatively couple a field to
$\sum_j\cos(Qj-\varphi)m_j$, take the infinite-volume limit and then
send the field to zero. If this selects an extremal ground state of
primitive period $p$ with nonzero $B_Q$, translation supplies $p$
distinct pure vacua in its orbit. Additional internal degeneracy would
require its own analysis. The central charge is measured within one
vacuum. When an interval and its complement both resolve the origins,
an equal translated superposition adds at most the constant $\log p$
to the mean interval entropy, leaving its logarithmic slope unchanged.
[Entropy and translations](../translation_breaking_and_c_20261207/README.md)

A small density of wrongly spaced walls alone cannot certify this order.
Concatenate $p$ equal segments of length $kp$, one perfect pattern of
each origin, around one ring. Its charge is exactly $3L/p$. The Fourier
amplitudes cancel, and only the neighborhoods of the $p$ segment
boundaries can violate the target pattern. As $k\to\infty$ the fraction
of such neighborhoods tends to zero with zero Bragg weight throughout.
These are test configurations, with a finite number of interfaces. A
ground-state proof needs control of interfaces and their quantum motion.

## A fixed-coupling bound on low-energy momenta

Consider the periodic physical bond with $a=4$, $0<w\le1$, real port
$\lambda$, conversion $g$, bridge $h$ and penalty $U>0$, the positive
unit express termination, wall chemical potential $\mu_W$ and any uniform
real field on letter $1$. The published schedule has
$\mu_W=\lambda^2/U+\nu\tau$, $\tau=(\lambda h/(2U))^2$,
$\lambda=t^5$, $g=t$, $h=t^{-3}$ and $U=t^{-12}$.
Put $N_C=\sum_j 1_{A,B,X_A,X_B}(j)$ and $M=\sum_jm_j=N_C+N_W$.
Every bond transition preserves $M$. Minimize energy at fixed
$M$, allowing the other additive charge to vary. For
$\Delta=1-|g|-h^2/U-\mu_W>0$ every such ground state obeys

$$
 \langle N_C\rangle\le \frac{2\lambda^2}{U\Delta}M .
 \tag{1}
$$

To prove (1), let $K$ be the sum of the eight signed head–data walks.
The positive and negative parts can be bounded by incident head
projectors, giving $-2N_C\le K\le2N_C$. The switch at a left wall is
bounded below by $-N_C$ and the conversion by $-|g|N_C$. The diagonal
head energy is at least $4N_C$. On a given bond complete the square of
the bridge against $U|sW\rangle\langle sW|$ for $s=A,B$. Its lower
bound is $-(h^2/U)|Ws\rangle\langle Ws|$. These projectors sum to at
most $N_C$ over bonds and species. Independently, the penalty on adjacent
heads absorbs the two port outputs $X_A B-X_B A$ at cost at most
$(2\lambda^2/U)|WW\rangle\langle WW|$. The number of $WW$ bonds is at
most $M$. All remaining penalties are nonnegative. The wall term is
$\mu_W(M-N_C)$. At fixed $M$ the single-site data field has a minimum
attained by an all-zero or all-one data word. A headless product trial
state attains this minimum together with wall energy $\mu_W M$. Comparing
upper and lower energies gives (1), uniformly in $L$.

Choose a translation eigenvector $\psi$ at the sector bottom $E_0$,
with physical momentum $P$. For an integer $l$ set
$\theta=2\pi l/L$ and $V_l=\exp(i\theta\sum_{j=0}^{L-1}jm_j)$.
The translated twist differs by the scalar $e^{-i\theta M}$, since
$m_0$ is integer valued. Thus $V_l\psi$ has momentum $P-\theta M$.
Only $K$ moves material across a bond, by one site in each walk.
The boundary phase agrees with the bulk since $e^{iL\theta}=1$.
The sum of the two variational energy differences at twists $l,-l$
is $-2(1-\cos\theta)\langle K\rangle$. Each difference is nonnegative.
Writing $\rho=M/L$ and $E(P')$ for the lowest energy at $M,P'$ gives

$$
 0\le E(P\pm2\pi l\rho)-E_0
 \le \frac{8\lambda^2 M}{U\Delta}(1-\cos(2\pi l/L))
 \le \frac{16\pi^2l^2\rho}{\Delta L}\frac{\lambda^2}{U}.
 \tag{2}
$$

At $\rho=3/p$ there are $p/\gcd(p,3)$ distinct sectors. On the
physical schedule $\lambda^2/U=t^{22}$ and (1)–(2) hold at fixed
sufficiently small $t>0$ for all compatible $L$. The unconstrained
ground-state filling at fixed microscopic couplings is a separate
selection question. The twist is the standard one-dimensional filling
argument with the coefficient evaluated directly for this bond.
[Yamanaka, Oshikawa and Affleck](https://arxiv.org/abs/cond-mat/9701141) ·
[Tasaki](https://arxiv.org/abs/1708.05186)

An oriented imaginary exchange of data $01\leftrightarrow10$ commutes
with every $m_j$. If its actual microscopic amplitude has magnitude
$|J|$, the above ground-energy comparison adds $|J|(L-M)$ to the
right of $\Delta\langle N_C\rangle\le2\lambda^2 M/U$. Indeed its
negative part on each bond is bounded by $|J|$ times the projector onto
$01,10$. Summing these projectors costs at most $L-M$. The uniform-data
trial still has zero exchange expectation. The twist identity itself
holds for this exchange at arbitrary strength.

## Distinguishing the two spectral signals

For the fundamental wavevector, write $b_L=\langle B_Q^\dagger B_Q\rangle$.
The exact double commutator in any fixed-$M$ ground state gives

$$
 \langle[B_Q^\dagger,[H,B_Q]]\rangle
 = -\frac{4\sin^2(Q/2)}{L^2}\langle K\rangle .
$$

If $b_L>0$, the trial states $B_Q\psi$ and $B_Q^\dagger\psi$
both have squared norm $b_L$. Each has excess energy, after normalization,
at most $8\sin^2(Q/2)\langle N_C\rangle/(L^2 b_L)$. Measuring $b_L$
therefore tests whether low-energy weight is carried by the very
observable that identifies translated origins. At $n=3$, for example,
the six-site pattern has a fundamental peak at $\pi/3$, while the
material-charge twist guarantees momenta separated by $\pi$. When
$3\nmid p$ the twist already reaches every candidate momentum, making
the order-parameter matrix element particularly important. Arbitrarily
many low-energy momenta as $p$ varies can also be carried by a single
liquid mode. A vacuum count or a central charge needs more information.

## Reproduction

The coordinating Codex assistant derived the bounds and checked them
against the literal physical transitions. The seven-state fixed-coupling
chat separately reviewed the charged transitions and the field-minimizing
trial state in the real Hamiltonian. The Python 3 standard-library
checker uses exact rational elimination for the positive local operator
in (1), checks which transitions enter both twist identities, and tests
the Bragg amplitude and equal-phase cancellation at multiple periods.
Run from the repository root. [Verifier](check.py) · [Results](checks.json)

```sh
python3 -B contrib/d7_trimer_translation_20261207/check.py
```
