# Entropy through the full logarithmic length

**[Proved.]** In any translation-invariant thermodynamic
ground state of
$XY+((2/\pi)g+h)YX+gZZ$, set $p=|g|\to0$,
$\lambda=\log(1/p)$, $\gamma=p^2\lambda$,
$\tau=h/\gamma$. Let $\tau$ vary in a fixed compact
interval. The [physical interval formula](CROSSOVER.md)
extends to all $1\ll\ell=O(\lambda)$,
$$
 S(\ell)=\frac16\log\ell+
     \frac16\log\big(1+\min\{\ell,1/|\tau|\}\big)
                                    +o(\log\ell) .              \tag{107}
$$
Use $1/0=\infty$. In particular $\ell\asymp\log(1/|g|)$
and $h=O(g^2)$ give the coefficient $1/3$. These are
joint limits on the microscopic qubits. The fixed
coupling infrared charge remains open.

## Excitations away from the quadratic scale

Use the [ground-state sample](SAMPLE.md) of $N\sim\lambda^4$
sites and its distant two-outcome measurement. We claim
that the slow excitation density in each outcome is
$o(1/\lambda)$. Write $n_\sigma(f)$ for the normalized
occupation of a slow reference annihilator $X=x(f)$ of
energy $e$ on the antiperiodic grid, as in (84).

First the proof of (84) with [(106)](DEFICIT.md) gives
uniformly for $e\ge1/\lambda$
$$
            n_\sigma(f)\le o(1/\lambda)+C/(\lambda e)^2 .        \tag{108}
$$
Indeed (81) on the derivative packet costs
$O(\|Df\|_2\log(2+\lambda)/\lambda)$ in (80), and the
common sign replacement now costs
$o(\|Df\|_2/\sqrt\lambda)$. All other errors there
are $O(1/\lambda)$. Consequently the right side of
(82) becomes $C/\lambda+o(e/\sqrt\lambda)$ since
$\|Df\|_2\le C(e+N^{-1/2})$. The positive-energy
estimate following (83) gives
$\|P XQ_\sigma\Omega\|\le C/(\lambda e)+o(1/\sqrt\lambda)$
since the additional term after division by $e$ in
the squared-norm inequality is $O(\lambda^{-3})$.
The weight outside $P$ is exponentially small up
to powers of $\lambda$ and (77) now has the improved
error from (105). This proves (108).

For fixed $A\ge1$, the contribution to the average
occupation from $e\ge A/\lambda$ is at most
$o(1/\lambda)+C/(A\lambda)$. This follows by summing
(108) over dyadic shells, using the uniform count
$C(1+Ny)$ below $y$.

## Excitations at the quadratic scale

Fix $0<a<1<A$. Uniformly for $a\le\lambda e\le A$
we have $n_\sigma(f)\to0$. In fact the dispersion
following (81) implies $|\tau|=O_A(1/\lambda)$ there,
as $z=2d_*(\tau)/\pi$ is bounded below. Take
$R=\lambda$ and $\epsilon=p^2$ in
[(98)](GENERATOR.md). These packets can occupy the
whole sample. Their derivative norms are $O_A(1/\lambda)$
and the zero extension error in the reference
commutator is $O(N^{-1/2})$ before rescaling. Since
$z\to z_0$, on the line
$$
          \|\mathcal D_\sigma X+\lambda e X\|
             \le C\lambda(N^{-1/2}+|z-z_0|\|Df\|_2)=o(1).
$$
It follows that
$$
            \|(G/p^2+\lambda e) P_b X\psi_\sigma\|\to0 .
$$
Positivity and $\lambda e\ge a$ give
$\|P_b X\psi_\sigma\|\to0$. Restore the discarded
part by (98), replace $\psi_\sigma$ by the measured
vector via (77), (83) and normalize. This gives the
claim along every such sequence, also for varying
momenta and detunings.

The contribution of this shell to the average is
$o_{a,A}(1/\lambda)$ by the same level count. Below
$a/\lambda$ just use occupation at most one, giving
$C(a/\lambda+1/N)$. Thus the limsup of $\lambda$
times the slow excitation density is bounded by
$C(a+1/A)$. Sending $a\downarrow0$ and $A\to\infty$
proves the assertion.

## Transfer to physical entropy

The active excitation density is $O(\sqrt{p+1/N}+1/N)$
by the sample estimate, hence also $o(1/\lambda)$.
Average the measured states over even translations on
the ring as in [(85)](SAMPLE.md). On $\ell=O(\lambda)$
sites, the total local excitation weight in either
outcome is $o(1)$, the covariance grid error is
$O(\ell/N)$, and the entropy cost of the seam mixture
error is $O(\ell^2/N)+o(1)$. These are exactly the
vanishing inputs to [the interval comparison](INTERVAL.md#entropy-on-growing-intervals).
The uniform free projector computation of (86)
therefore still applies. Halving the doubled answer,
mixing signs and restoring spin parity as there proves
(107).

Codex GPT-6, 2026-12-19. Analytic proof.
No independent review.
