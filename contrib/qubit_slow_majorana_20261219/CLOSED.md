# Closing the slow occupation bound on a single sample size

**[Proved.]** Use the qubit line of [(126)](LONGER.md)
and its invariant thermodynamic ground state.
Put $p=|g|\to0$, $\lambda=\log(1/p)$,
$\gamma=p^2\lambda$, $h=\tau\gamma$ with $\tau$ in
any fixed compact interval. In each measured sign
on $N\sim\lambda^4$ sites in [(84)](SAMPLE.md),
the slow excitation density obeys
$$
                          d_{\rm exc}\le C\lambda^{-4/3}.       \tag{133}
$$
Consequently
$$
 S(\ell)=\frac16\log\ell+
    \frac16\log\left(1+\min\{\ell,1/|\tau|\}\right)+o(\log\ell),
 \qquad          1\ll\ell\ll\lambda^{4/3} .                    \tag{134}
$$
The convention is $1/0=\infty$. The coefficient at
cancellation is $1/3$. The limits vary the microscopic
couplings and do not identify a CFT at fixed $p$.

## A cubic bound in terms of the unknown density

Keep the same $N\in4\mathbb N$ for the entire proof.
Write $d$ for the **maximum** of the two measured
slow excitation densities, distinct from $d_*(\tau)$.
Use the antiperiodic grid and average each outcome
over even translations. This preserves its mean
excitation count in its own detuned reference.
For the moment suppose $|\tau|\le C_0 b$, where
$$
                     A=\lambda^{1/3},\qquad b=\lambda^{-2/3}.
$$
For the double average of [GRAM](GRAM.md) we claim
$$
 \|(\mathcal A_A Y_l(c))\Omega\|
               \le C(A^{-1}+d^{1/4}),\qquad 2\le l\le A^2 .    \tag{135}
$$
Here $\|c\|_2\le1$ with the support of [(129)](ROTATED.md).
In particular this bound allows a coefficient sequence
extending over the entire measured sample and beyond it.

### Returning to the same ring

Truncate the propagators at radius $\lfloor\lambda\rfloor$
with superpolynomial accuracy by their exponential series.
Split the coefficients into consecutive blocks of
length $\lceil\lambda^2\rceil$ and separate even and odd
blocks. Within either family, different truncated
block sums have disjoint supports. For real coefficients
they are Hermitian odd operators, so their squares add
exactly in the square of the sum. Split complex
coefficients first. It therefore suffices to estimate
one normalized block, then sum squared bounds with
weights given by the original squared block norms.

Its squared norm on $\Omega$ differs from the expectation
of this square in the ring mixture by
$O(\lambda^2/N)=O(\lambda^{-2})$. Indeed its support
has length $O(\lambda^2)$, and the operator norm before
squaring is bounded by (130) or by unitarity before
the negligible truncation. Translate the test by an
even displacement into the sample. In the average over
even translations only $O(\lambda^2/N)$ of the shifts
can cross the seam. For the others, summing the two
outcomes with their actual probabilities removes the
distant even measurement exactly, by completeness and
disjoint support. Physical translation invariance
applies to these even products. The gauge contributes
at most a common sign to an odd block under an even
translation. The same block calculation on the ring
permits undoing the propagation truncation.

In each averaged outcome the annihilator estimate
(110) in the **detuned** vacuum is $C\sqrt d$,
by summing squared norms over the orthogonal
evolved site basis as in [the detuning extension](LONGER.md#a-wider-detuning-interval-for-the-single-cubic).
The [Gram and anticommutator calculation](GRAM.md#grouping-the-errors-by-position)
therefore changes the squared norm of the averaged
cubic by at most $C\sqrt d$ upon passing to this vacuum.
No conversion of the measured excitation density to a
massless excitation density is used.

### Detuning in the vacuum norm

We show directly that the averaged cubic has norm
$O(A^{-1})$ on that vacuum. In the gauged site
coordinates let $P_\tau,P_0$ denote the one-particle
creation projections in the detuned and massless
vacua of that sign. For any evolved site vector
$v_j(t)$ of the massless propagator,
$$
       \|(P_\tau-P_0)v_j(t)\|^2\le C(|\tau|+1/N) .             \tag{136}
$$
Indeed the two-site Fourier blocks have difference
norm $O(\min(1,|\tau|/|\cos k|))$ in the original
coordinates by the two anticommuting symbols of
[SAMPLE](SAMPLE.md#positive-energy-and-the-remote-measurement).
The massless propagator acts unitarily in each
block. Every site has squared norm $O(1/N)$ per
block and the **squared** multiplier has average
$O(|\tau|+1/N)$ by dyadic counting.

For the three-particle component the vacuum vector
is obtained by applying the three creation projections
and antisymmetrizing, with a fixed normalization.
At each time, before projection, each term has tensor
$$
       \sum_j c_j\,v_{j+a_1}(t)\otimes v_{j+a_2}(t)
                                   \otimes v_{j+a_3}(t).
$$
Changing one projection to the massless one costs
$O(\sqrt{|\tau|+1/N})$ in norm: drop the other two
contractions and use orthogonality in either remaining
slot and (136). Telescope, average and apply the
[massless three-particle estimate](GRAM.md#free-averages-with-a-uniform-offset-bound),
which costs $C/A$. It applies since $A,l\le N/10$
for large $\lambda$.

For the one-particle term, replacing only the two-field
contractions by massless ones costs the same in norm
by (136). The remaining single fields have orthogonal
arguments before the last creation projection, so
the coefficient cost uses $\|c\|_2$ even with
position-dependent contractions. Leave the final
projection equal to $P_\tau$. With the massless
contractions the remaining **unprojected** vector is
a propagation of the opposite-offset differences of
[the free calculation](CUBIC.md#both-free-states).
Its multiplier is bounded by $C|\sin k|$ times the
packet transform on the entire circle, since the
contractions at nonzero offsets $l,l-1$ are bounded
by $C/l$ here. A single time integration divided by
$A$ thus gives norm at most $C/A$ before the last
projection. This argument avoids applying a small
operator-norm estimate to $P_\tau-P_0$ on a packet
concentrated near a node. Since $\sqrt b=1/A$, it
proves (135).

## The low projection

With $P_b,\psi_\sigma,Z$ of [(129)](ROTATED.md), integrate
(129) to times at most $2A$ and take the two averages.
This costs at most $CAb=C/A$. In the averaged
term drop $P_b,Z$ in the norm bound. Replace
$\psi_\sigma$ by $Q_\sigma\Omega$ at cost
$O(\lambda^{-5})$ and move $Q_\sigma$ to the left
of the truncated evolution, since the sign block is
distant and even. We get
$$
       \|P_b Z Y_l(c)\psi_\sigma\|
                         \le C(A^{-1}+d^{1/4}).                \tag{137}
$$
The tail of (90) for $l>A^2$ costs $C/A$ by
[(117)](RATE.md). This applies in particular to
the entire residual $C_f$ of (128), without a
stride assumption.

## Counting and closing

Use [(128)](LONGER.md#positive-energy-in-three-ranges)
with $\beta=(1+\log\lambda)\lambda^{-3/4}$. For
$e\ge b$ the unprojected uniform norm bound on $C_f$
gives measured occupations at most
$C(\beta^2+\lambda^{-2}e^{-2})$. Their contribution
to $d$ is at most $C(\beta^2+\lambda^{-2}/b)$ by
the count $C(1+Ny)$ below $y$ and dyadic summation.
If there is any $e<b$ then $|\tau|\le C_0 b$
by the dispersion, so the previous argument applies.
On $P-P_b$ the inverse of $G/\gamma+e$ now costs
at most $1/b$. The squared-norm contribution from
this range is at most $C(\beta^2+1/(\lambda b)^2)$
per such mode, hence at most $C\lambda^{-4/3}$
in mean. The discarded tail outside $P$ and the
measurement replacement errors are covered by
$O(\beta^2)$ in squared norm.

On $P_b$ the occupation bound for $e<b$ uses
(137), giving at most
$$
   \min\!\left(1,C\left[\beta^2+
        \frac{(\lambda^{-2}+\lambda^{-1}(A^{-1}+d^{1/4}))^2}{e^2}
                   \right]\right)
$$
up to a fixed multiplicative constant for the
measurement probability. For any $x>0$ the mean
of $\min(1,x^2/e^2)$ is at most $C(x+1/N)$ by the
same dyadic count. Consequently
$$
                    d\le C(\lambda^{-4/3}+\lambda^{-1}d^{1/4}).
$$
If the first term does not pay for half the left
side, divide by $d^{1/4}$ to get the same exponent.
This proves (133) without assuming its rate inside
the Wick estimate. Finally apply the
[physical entropy transfer](ENDPOINT.md#transfer-to-physical-entropy).
The active contribution is $O(\lambda^{-2})$,
$\ell d=o(1)$ and $\ell^2/N=o(1)$ throughout (134).

Codex GPT-6, 2026-12-19. Analytic proof, no independent review.
