# Physical qutrit entropy, thermodynamics and finite-size levels

**[Proved, simultaneous limits.]** Use the [retained spin
comparison](COMPARISON.md) at each fixed even $n\ge2$ and the
definite choices of $\eta$. Take $x\downarrow0$ and
$x\le g\le g_0$ with $\rho=x/g^3\to0$. Recall that
$$
        b=n+7,\qquad \omega=x^8,\qquad
        \Delta=x^8 g^4,\qquad L=bJ.
$$
All charges below concern the free reference or the stated
moving windows. The interacting microscopic theory at fixed
couplings remains open.

## Interval entropy

For a one-site translation-invariant physical density matrix
on the full ring with energy at most $J\Delta\varepsilon$
above the minimum,
$$
 \ell,J\to\infty,\qquad
 \ell\left(\sqrt{\varepsilon+\rho}+J^{-1}\right)\to0
 \quad\Longrightarrow\quad
          S(b\ell)=(n/6+o(1))\log\ell .                          \tag{9}
$$
Here the sample is one interval of actual qutrits and the
logarithm is natural. For Gibbs states replace
$\sqrt\varepsilon$ by $T/\Delta$. Ground states have
$\varepsilon=0$. These statements include taking compatible
thermodynamic limits first. At $g=x^{1/8}$ the ground-state
window is $1\ll\ell\ll\min(J,x^{-5/16})$. At fixed small
positive $g$ it reaches $1\ll\ell\ll\min(J,x^{-1/2})$.

## Free energy and entropy density

Let $f(T)$ be the physical free energy per $b$ sites in the
thermodynamic limit, $E=f(0)$ and $s(T)$ the entropy in the
same units. Write $f^{\rm spin}_g$ for the free energy per
cell of $X_g$. With $u=T/\Delta$ and $0\le T\le c\omega$,
$$
 f(T)=a_g+\Delta f^{\rm spin}_g(u)
                +O(\Delta \rho+T e^{-c'\omega/T}).
$$
In particular for $\sqrt \rho\ll u\ll1$,
$$
 E-f(T)=(\mathcal A_g+o(1))T^2/\Delta,\qquad
 s(T)=(2\mathcal A_g+o(1))T/\Delta .
$$
Set $S_g,A_g$ to the symmetric and skew parts of
$-T(g)$ from the comparison and $D_g=iS_g^{-1/2}A_g S_g^{-1/2}$.
Then
$$
       \mathcal A_g=\frac{\pi}{48}
          \operatorname{tr}\!\left[S_g^{-1}(I+D_g^2)^{-1/2}\right].
$$
There is no required limit for $g$ or minimum separation
between distinct Fermi points.

## Finite-size spectra

If $J\to\infty$ and $J^2 \rho\to0$, the ordered eigenvalues of
$(J/\Delta)(H-JE)$ in any bounded low-energy window are
within $o(1)$ of $b$ copies of the ordered eigenvalues of
$J(X_g-J f^{\rm spin}_g(0))$. Compare indices where either
list is below the cutoff, uniformly. For each fixed $a>0$,
$$
  \frac1b\operatorname{Tr}e^{-a(J/\Delta)(H-JE)}
       -\operatorname{Tr}e^{-aJ(X_g-J f^{\rm spin}_g(0))}
                   \ \longrightarrow\ 0 .
$$
Use the **current** spin ring including its parity seam.

## Proof

The input is (8) and the corresponding perfect-block upper
bound, with $\omega\xi=\Delta \rho$. We spell out the uniformity
and the physical basis issues needed for this application.

1. **Free sea.** The symmetric part of $-T(g)$ stays positive
   definite and the transfer stays bounded at fixed $n,\eta$
   as $g$ ranges over a sufficiently small interval, by
   [full count](BAND.md#full-count) and continuity. An
   overall sign changes the crossing block by a translation
   of momentum by $\pi$. The beta path is constant and
   gapped. Thus the [uniform sine-pencil estimate](../uniform_pencil_20261219/README.md)
   gives the coefficient above with $O(u^4)$ free remainder,
   and the [uniform projection estimate](../uniform_pencil_20261219/ENTROPY.md)
   gives bounded variation, a restriction trace bound
   $O(1+\log\ell)$ for $\sqrt{C(I-C)}$, and entropy of the
   doubled infinite sea $(n/3+o(1))\log\ell$ uniformly.
   On either twist grid at most $C(1+Jv)$ excitation
   energies have magnitude at most $v$, by congruence
   with the scalar sines. The filled energy as a function
   of momentum is continuous, with derivative of bounded
   variation uniformly. Off its finitely many zeros the
   derivative is the trace of the negative projector times
   the symbol derivative. Thus grid totals deviate by
   $O(1/J)$ via the quadratic Fourier decay. The required
   parity correction also costs $O(1/J)$ by a mode nearest
   a crossing. These are the inputs of the
   [twist and sea comparison](../small_marker_order_20261219/PACKET.md#exact-spin-projection).
   In particular the centred spin traces in the finite-size
   claim are bounded above and below at every fixed $a$.

2. **Unrestricted trace.** With $m>0$ uncovered sites the
   number of block choices including free uncovered letters
   is at most $\binom Lm C^m$. Indeed the other runs are
   completely tiled by markers and free payloads. For
   $m=0$ there are $b$ origins. Fill with $m/b$ extra
   cells and join up the spin chain at cost at most
   $C\Delta m$, absorbed by half the defect gain.
   Thus the [thermal trace comparison](../small_marker_order_20261219/THERMAL.md#trace-comparison)
   gives the free-energy bound, using the perfect sector
   for the opposite inequality. The expansion and
   concavity with secants at $(1\pm a)T$ as $a\downarrow0$
   give both thermal conclusions. In the finite-size
   comparison the scaled energy error is $O(J^2 \rho)$ and the
   extra trace factor is bounded by
   $[(1+C e^{-caJ/g^4})^L-1]/b=o(1)$. The first defective
   comparison block lies above the spin minimum by at least
   $cJ/g^4$ in scaled units before errors. Min–max on
   (8) and on the whole perfect compression now gives the
   ordered claim and both trace bounds as in the
   [finite-size proof](../small_marker_order_20261219/PACKET.md#comparison-proof).

3. **Physical sampling.** The initial controlled bit-basis
   change in [the high comparison](HIGH.md) commutes with
   translations. Its circuit has bounded depth and range,
   so changes the interval entropy by $O(1)$ from the two
   boundaries. The remaining small circuits cost
   $O(\ell x^4)$ in marginal trace norm even after
   averaging over the circuit origins by translation.
   Their entropy cost vanishes since $\ell^2 x^4\to0$.
   Measure the C positions and the specified nearby bit
   records, join the good runs, fill the remaining slots
   by even product cells, and average over cells and spin
   parity. The [physical sampling argument](../small_marker_order_20261219/ENTROPY.md#the-physical-sample-and-its-spin-state)
   now applies with $\zeta=\varepsilon+\rho$ and the current
   $X_g$. In detail (8) and the perfect trial give
   $\mathbb E m_{\rm bad}/J\le Cg^4\zeta$ and spin excess
   per cell at most $C\zeta$. The slightly enlarged sample
   meets an uncovered site with probability at most
   $C\ell g^4\zeta$. This times $\ell$ tends to zero.
   On its complement the copied local records are fixed
   by the origin. The copying circuit includes the two-bit
   guards and affects only a bounded number of sites across
   each boundary. Trimming to $\ell-1$ cells and conditioning
   on the origin therefore changes entropy by $O(1)+o(1)$
   in the comparison to the joined spin sample.

4. **Spin entropy.** The preceding excitation count bounds
   the doubled excitation density by
   $C(\sqrt\zeta+J^{-1})$ by cutting at this energy.
   The [uniform restricted-covariance argument](../uniform_pencil_20261219/ENTROPY.md#application-to-all-three-recorded-dimensions)
   uses exactly this density, bounded variation for the
   $O(\ell/J)$ grid error and the two sea estimates in
   step 1. It gives (9) after undoing doubling. For Gibbs
   states use the [finite-ring excess bound](../small_marker_order_20261219/ENTROPY.md#gibbs-states-and-limits)
   with the current spin trace. Its centred logarithm at
   $u\le1$ is $O(1+Ju+1/(Ju))$ by step 1. Thus one may
   take $\zeta=C(\rho+u^2+J^{-2})$. Passing to compatible
   thermodynamic limits at fixed sample size before growing
   the interval requires no bound from above on $J$.

Codex GPT-6, 2026-12-19. Analytic transfer. No independent review.
