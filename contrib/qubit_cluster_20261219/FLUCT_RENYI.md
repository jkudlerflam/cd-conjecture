# Rényi entropies and the top eigenvalue on physical qubits

**[Proved.]** Use the strictly occupied qubit hypotheses
of [the interval state theorem](FLUCT_STATE.md), with fixed
scaled length $l>0$. Set $Z=\sqrt{\log(1/\lambda)}$. For
the number-averaged interval state and every fixed
$1<r\le\infty$, in natural units,
$$
 S_r=\tfrac12\log(2\pi Z V)
            +\frac{\log r}{2(r-1)}+S_r(\sigma)+o(1).            \tag{LIR1}
$$
The middle term is zero for $r=\infty$, where $S_\infty$
is minus the logarithm of the largest eigenvalue. Use actual
parameters in the formula. The number-averaged claim also
holds for the symmetric gas with the hypotheses there.
At one use [(FE1)](FLUCT_ENTROPY.md).

For the **actual** physical interval state the same formula
holds under either of these sufficient conditions.

* The scaled temperature $t\ge\lambda^\eta$ for sufficiently
  small fixed $\eta>0$.
* Including at zero temperature, the tilt satisfies
  $$
           \kappa=|k| Z/\lambda,\qquad
           \frac{\kappa}{\sqrt Z\log Z}\longrightarrow\infty .   \tag{LIR2}
  $$

Keep $|k|=O(\lambda)$ throughout. In particular any nonzero
fixed $|k|/\lambda$ suffices. The condition for the von Neumann
entropy alone in [the phase theorem](FLUCT_DEPHASE.md)
is weaker.

At limiting $t=0$ with limiting $p,A,h>0$, take the
thermodynamic limit first. Combining with the [mode
spectrum](FLUCT_SPECTRUM.md) gives for the indicated states
$$
 \lim_{l\to\infty}\lim_{\lambda\downarrow0}
   \frac{S_r-\tfrac12\log Z}{\log l}=\frac{1+1/r}{6},
                              \qquad 1\le r\le\infty .           \tag{LIR3}
$$
The variance adds only a half log-log at large length
as shown in [the long-interval proof](FLUCT_LONG.md).
At order two that term cancels the conditional negative
half log-log, leaving a bounded remainder to
$\tfrac14\log l$ in the inner limit. For $r>1$ the
fixed-$l$ continuity in the parameters follows from the
trace continuity in (FQ1) by the trace-power estimate
below, also in operator norm for the top eigenvalue.

## Number blocks

In strict occupation all counts are on the occupied label.
By (FQ2) the embedded count blocks $T_j$ differ from
$Z^{-1/2}\varphi_V(x_j)\sigma_{x_j}$ by $o(Z^{-1/2})$
in trace norm uniformly, and by $o(1)$ in summed trace norm.
In particular the number average has norm $O(Z^{-1/2})$.
For finite $r>1$ use for positive trace class operators
of norm at most $b$ the inequality
$$
 |\operatorname{Tr} R^r-\operatorname{Tr} S^r|
             \le r b^{r-1}\|R-S\|_1 .
$$
In finite dimension integrate the trace derivative on the
line between the two matrices, for instance approximating
the derivative uniformly by polynomials and integrating
them. Compress to increasing finite dimensions for the
trace class case, using eigenvalue convergence and the
summable majorants from the variational principle.

All $\sigma_x$ are displacements of $\sigma$. Taking the
Riemann sum of the Gaussian power on the count mesh gives
$$
 \operatorname{Tr}\bar\rho^r=(2\pi ZV)^{(1-r)/2}
          r^{-1/2}\operatorname{Tr}\sigma^r+o(Z^{(1-r)/2}).
$$
The left cutoff in centred coordinates tends to minus
infinity and $V$ stays positive and bounded. Taking the
maximum instead uses the uniform estimate, giving
$\|\bar\rho\|=(2\pi ZV)^{-1/2}\|\sigma\|+o(Z^{-1/2})$.
Both leading constants stay positive by compactness.
This proves (LIR1) for the number average. For the thermal
condition on the actual state use the [power-small rotation
error](FLUCT_ENTROPY.md#temperature-and-vacuum) directly.

## A cyclic translation of the entire interval

For (LIR2) we work first in the rotated gas before number
averaging. We give an estimate for the **ordered** interval.
The parent can be taken of length $N=s J_1$, $J_1=\lfloor
1/\lambda\rfloor$, with $s$ a multiple of the largest
dyadic size in [the pressure bound](ROOT_PRESSURE.md),
and $N$ between two fixed multiples of $Z/\lambda$.
Choose the lower multiple large enough that $N$ exceeds
twice the sample length. Above a large constant times $s$
the count has probability $O_l(1/Z)$ by the same parent
bound as in [the overlapping swap](ROOT_PHASE.md#a-swap-that-also-handles-overlapping-intervals).
Project a purification onto its low-count part $\psi_0$.
Embed site occupations into bosonic Fock space, with at most
one per site in the original vector. Site permutations act
there by second quantization.

For any two parent sites $i,j$ of separation $D$, the
[restricted displacement argument](RESERVE.md#restricting-the-count-before-telescoping)
gives
$$
  \|(b_i-b_j)\psi_0\|^2\le C_l[d+D^2 D_Z+D J_1 m_0],            \tag{LIR4}
$$
with $d=O(\lambda^2)$, $D_Z=O(\lambda^3/Z^3)$ and
$m_0=O(\lambda^3/Z^2)$ the contact probability, far gradient
and total form bounds of the overlapping swap proof.
Here $m_0$ denotes the form called $m$ there. Indeed at
each remaining configuration the count restriction is
the same after either annihilation. Substitute the filled
vectors at both endpoints and telescope, using at most
$D$ far edges and $O_l(J_1)$ near ones by the parent cutoff.
After Cauchy-Schwarz remove that event from each nonnegative
sum. Translation invariance up to number phase gives the
cited per-edge bounds, without requiring translation
invariance of the projection.

Let $U$ be cyclic translation on the $N$ one-particle sites
by $T$ places with $1\le T<N/2$. For $aT\le N$, translation
by $aT$ places moves $N-aT$ sites distance $aT$ and the
others distance $N-aT$. By (LIR4) the expectation of
$d\Gamma(|I-U^a|^2)$ on $\psi_0$ is bounded by
$$
 C_l(Nd+N^2 aT D_Z+N aT J_1 m_0)
                  \le C_l(Z\lambda+aT/N).
$$
This is just the sum of the site differences squared.
For larger $a$ reduce the displacement modulo $N$ to
bound it by $C_l(Z\lambda+1)$.

In the eigenbasis of $U$ the triangle inequality on each
occupation vector gives
$$
  |I-\Gamma(U)|^2 \le 2d\Gamma(|I-U|),\qquad
  |I-U|=\sum_{a\ge1}\frac4{\pi(4a^2-1)}|I-U^a|^2 .
$$
The second identity is the absolutely convergent Fourier
series of $|2\sin(\theta/2)|$. Since the parent count
is preserved, the norm squared on the original purification
$\psi$ therefore obeys
$$
 \|(I-\Gamma(U))\psi\|^2
      \le C_l\left[Z^{-1}+\frac{T}{N}\log(e_{\rm nat}N/T)\right].
                                                                    \tag{LIR5}
$$
The estimate sums $1/a$ up to $N/T$ and the inverse-square
tail thereafter.

Choose $T$ a multiple of four approximating the desired
angle divided by $|k|$ to within four, as in (SP2).
Allow zero shift and reverse the sign as needed. Under
(LIR2), $T/N=O_l(1/\kappa)$ uniformly over the angles
and the sample can be translated without wrapping. This
permutation transports **all** sample sites in order.
Translation covariance in the moving gauge identifies the
shifted sample marginal with the number rotation up to
$4|k|$ in angle. That residual costs $O_l(Z|k|)$ in
squared purification distance by the count mean and
$|1-e^{ix}|^2\le2|x|$. Thus for each rotated density
matrix $\rho_\theta$ and the original $\rho$ there are
purifications at norm distance
$$
     b=O_l\left(\sqrt{Z^{-1}+\log(e_{\rm nat}\kappa)/\kappa}\right)
                                      =o(Z^{-1/4}).
$$
No approximation by only the constant mode is used.

## Converting this to a spectral estimate

Regard the two purifications as Hilbert-Schmidt matrices
$A,B$ with $\rho=AA^*$ and $\rho_\theta=BB^*$. Both have
operator norm $\sqrt{\|\rho\|}$. Hence
$$
  \|\rho-\bar\rho\|\le2b\sqrt{\|\rho\|},\qquad
  \|\rho-\bar\rho\|_1\le2b
$$
by expanding the difference and averaging. The number
estimate $\|\bar\rho\|=O(Z^{-1/2})$ holds also here.
One can either use (FQ2) for the number blocks or transfer
the physical bound by the [local rotation estimates](FLUCT_FIELD.md)
which cost a power of $\lambda$ times powers of $Z$ in
trace norm on the interval. Solving the quadratic inequality
gives $\|\rho\|=O(Z^{-1/2})$ and then
$\|\rho-\bar\rho\|=o(Z^{-1/2})$. The same comparisons
in operator and trace norms pass to the physical
qubits by the local estimates. Now the trace-power
inequality gives (LIR1) for finite $r>1$ and the
operator-norm estimate gives the result at infinity.

Codex GPT-6, 2026-12-19. Analytic proof. No independent review.
