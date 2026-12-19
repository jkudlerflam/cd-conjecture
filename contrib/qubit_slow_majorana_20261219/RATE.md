# An explicit spin gap bound below the quadratic scale

**[Proved.]** On the physical nearest-neighbour qubit
line of [(71)](GAP.md), put $p=|g|\to0$,
$\lambda=\log(1/p)$ and $\gamma=p^2\lambda$.
Uniformly for real exchange detuning $h$, in invariant
thermodynamic ground representations,
$$
        \Delta_{\rm spin}\le C\big(p^2\lambda^{-1/4}+|h|\big).
                                                                    \tag{113}
$$
Furthermore the [continuum packet limit](CONTINUUM.md)
and spectrum conclusions (101)–(103) hold with the
longer range of lengths
$$
              1\ll R\ll\lambda^{5/4},\qquad
                           hR/\gamma\to m\in\mathbb R .         \tag{114}
$$
These are upper bounds on a positive gap and
simultaneous limits. They leave open the possibility
of exact gaplessness at fixed couplings.

## Projecting the paired cubic

For now require $|h|\le C_0 p^2$ and take
$P_b={\bf1}_{[0,\gamma/\sqrt\lambda]}(G)$.
In [(94)](OVERLAP.md) suppose the sequences including
$c$ have stride-two difference norm at most $C_1/\lambda$
and are supported within $\lambda^5/2$ of zero. Keep
the bounded Euclidean norms and bounded word length.
Then uniformly for $2\le l\le\sqrt\lambda$,
$$
        \|P_b Z_1 Y_l(c) Z_2 T\Omega\|\le C\lambda^{-1/4}.       \tag{115}
$$

First put $Z_2=I$, $A=\lambda^{1/4}$ and
$W(t)=Z_1\alpha_t(Y_l(c))$, $0\le t\le2A$.
The quantitative version of (95) needed here is
$$
 \|P_b(\delta W(t)) T\Omega\|\le
 C\left[\lambda^{-1/2}+
                  (1+t)^{3/2}\log(2+\lambda)/\lambda\right].     \tag{116}
$$
We detail the dependence on offsets and time.

* For a translate sum of an odd monomial on at most
  three sites at offsets bounded by $4\lambda$, all
  constants in the proof of (95) are uniform.
  Only a bounded number of relative offsets of a
  differentiating bond can meet the monomial.
  Each resulting support and its overlap count
  have bounded cardinality. The parity-restricted
  Euclidean estimates, including the $J$ commutator
  estimates in (68), use only these counts. The
  radius enters (96) only through the logarithm.
  Applied to a word with one such factor the proof
  therefore gives
  $$
  \left\|P_b G W T L_0\Omega/\gamma+
                  2P_b(\delta W)T L_0^2\Omega\right\|
                                    \le C\log(2+\lambda)/\lambda.
  $$
  The detuning here costs $O(1/\lambda)$.
* For a single evolved field the sum of absolute
  coefficients is $O(\sqrt{1+t})$. Up to distance
  $C'(1+t)$ this follows by orthogonality and
  Cauchy–Schwarz, and beyond that by the exponential
  series of (93) for sufficiently large $C'$.
  The tail beyond $\lambda$ is smaller than any
  inverse power uniformly over the stated times.
  Substitute these sums into three fields. The
  preceding error grows by at most $C(1+t)^{3/2}$.
  Removing the truncation in the displayed expression
  costs a negligible error since $P_b G/\gamma$
  is bounded and each monomial sum is bounded also
  after applying $\delta$.
* Now use the actual unsplit norms
  $\|W(t)\|+\|\delta W(t)\|\le C$. Indeed the free
  evolution is isometric and commutes with $\delta$,
  and the initial derivative obeys the same odd-support
  estimate. Thus the first term with $G$ costs only
  $O(\lambda^{-1/2})$. By (77)–(79) and
  $\|[D_*,L_0]\|\le C/M$, replacing $L_0^2\Omega$
  by $(d_*(\tau)/\pi)^2\Omega$ costs $O(\lambda^{-1/2})$
  as well. The scalar stays bounded away from zero.

This proves (116). The part differentiating $Z_1$
costs $O(1/\lambda)$ by hypothesis. Integrate (116)
to time at most $2A$, then average twice as in
[(109)](GRAM.md). The total error is bounded by
$$
      C\left(A/\sqrt\lambda+A^{5/2}\log(2+\lambda)/\lambda\right)
                                                       =O(\lambda^{-1/4}).
$$
Drop $P_b$ and $Z_1$ in the remaining norm bound and
move $T$ left using the negligible propagation tail
and disjoint supports. Equation (109) gives (115)
when $Z_2=I$.

## Overlap and summation

In [the overlap proof](OVERLAP.md#moving-the-remaining-factors)
the cost of replacing $b_{j+a}$ by $b_{j+r}$ is now
$O(l/\lambda)$, and commuting the resulting even sums
through remaining packets costs $O(\lambda^{-1/2})$
by telescoping the squared amplitudes. Take the
stride-two average of length $H_0=\lceil\sqrt\lambda\rceil$.
Its replacement costs $O(H_0/\lambda)$. All these
bounds are uniform since the number of offsets
in the anticommutator is bounded independently of $l$.

The squared norm on $\Omega$ of each averaged
$V_{j,r}$ is $O(H_0^{-1}+\lambda^{-1/2})$. Indeed
pass to the ring of the [Wick estimate](GRAM.md)
with the stated seam error. For the bounded number
of factors in each product of two local terms, (110)
gives Wick error $O(\lambda^{-1/2})$, regardless
of the offsets. In either free ring state the mean
is exactly zero by the same parity cancellation as
on the line. The contractions of distinct sites
are imaginary and antisymmetric, with displacement
taken locally away from the seam. Each connected
Wick term has at least two cross contractions.
Each such contraction, as a function of the difference
of the averaging indices, has bounded squared sum
independent of all offsets. This follows from the
orthogonal covariance of the pure ring vacuum, or
from the geometric sum bound of (109).
Use Cauchy–Schwarz for two of them and bound the
rest by one. This proves the squared norm estimate.
The absolute weight sum of the averages is bounded
as in (94), so the overlap errors give (115) in full.

The omitted coefficients of [(90)](GRADIENT.md)
satisfy for $L\ge2$
$$
                  \sum_{l>L}|r_l|\le C/\sqrt L .                \tag{117}
$$
Indeed $|q_l(u)|\le C/|l|$ for $l\ne0$ by the bounded
variation of the exponential integrand in (59),
uniform in $u$. For $u\le\sqrt L$ use this in the
quadratic formula for $b_l$ and sum $O(1/l^2)$ for
$l>L$ (enlarge constants for small $L$). For
$u>\sqrt L$ integrate the adjacent sum bound
$C/(1+u)^2$ preceding (70). This proves (117).
Use it at $L=\lfloor\sqrt\lambda\rfloor$, with the
uniform odd-sum norm for the tail of (90). Thus the
whole cubic in (100) costs $O(p^2\lambda^{-1/4})$
after projection on the vectors of (115).

## Generator and positive spectrum

Write $b_p=p^2\lambda^{-1/4}$. Use the sign vectors
$\psi_\sigma$ of [(98)](GENERATOR.md). For bounded
packet words there with $\|Df\|_2\le C_1/\lambda$
on every factor, let $\mathcal L_\sigma$ be the
derivation
$$
       \mathcal L_\sigma x(f)=
                   i x((hD_a-\sigma z_0\gamma D)f).
$$
Then
$$
 \begin{split}
       \|(I-P_b)W\psi_\sigma\|&\le C/\sqrt\lambda ,\\
       \|G P_b W\psi_\sigma-P_b(\mathcal L_\sigma W)\psi_\sigma\|
                                             &\le C b_p .       \tag{118}
 \end{split}
$$
Indeed the first line is the discarded weight proof
of (98) at $R=\lambda$, keeping its rate. For the
second the errors displayed in (99) and (100) are
$O(p^2\log(2+\lambda)/\lambda)$ or smaller. Apply
(115)–(117), replacing $\psi_\sigma$ in the cubic
by $Q_\sigma\Omega$ at cost $O(p^2\lambda/\sqrt M)$.
In the derivative term use (79) and
$|d_*(\tau)-s|\le C|\tau|$ by the local Lipschitz
estimate after (18). This costs $O(p^2/\sqrt\lambda)$.
The incoming generator on $\psi_\sigma$ costs
$O(p^2/\lambda)$. These are all within (118).

For (114), it suffices by (101) to consider $R\ge\lambda$.
Then $h=O(p^2)$ and all discretized arguments satisfy
the derivative bounds in (118), also at bounded
evolved times. Divide by $\epsilon=\gamma/R$.
The error is $O(R/\lambda^{5/4})=o(1)$, so (102)
and the rest of that proof go through.

For (113), (71) handles subsequences on which
$|h|/p^2$ stays bounded below. On a sequence with
$h=o(p^2)$ choose bump lengths $R,M_0 R$ as in the
[last part of (97)](GENERATOR.md#positive-spectral-weight-below-the-quadratic-scale),
where
$$
                 R=\kappa\gamma/(b_p+|h|).
$$
For every fixed $\kappa>0$ we have $R/\lambda\to\infty$.
The constants in (118) can therefore be taken independent
of $\kappa$, since all three derivative norms are
eventually at most $1/\lambda$. With $u,v,a$ as in
that proof, the norms of $u,v$ tend to $1/\sqrt2$,
$Ra\to A_0>0$ and $R\|Db\|_2\to A_0/M_0$.
Equation (118) gives
$$
 \begin{split}
 \|Gu\|+\|Gv\|&\le C(\gamma/R+b_p+|h|),\\
 \|Gu+i z_0\gamma a v\|
       &\le z_0\gamma\|Db\|_2\|\psi_+\|+C(b_p+|h|).
 \end{split}
$$
Fix $M_0>2$, then choose $\kappa$ small enough that
$|\langle v,Gu\rangle|\ge c\gamma/R$ eventually.
The positive-spectrum test (72) gives (113). Any
unbounded ratio in (113) would admit one of the two
subsequences considered, proving uniformity.

Codex GPT-6, 2026-12-19. Analytic proof.
No independent review.
