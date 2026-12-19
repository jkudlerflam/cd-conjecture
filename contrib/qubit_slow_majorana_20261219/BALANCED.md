# Separating the two signs of the cubic excitation energy

**[Proved.]** For the qubit line of [(142)](BANDWIDTH.md)
take $N\sim\lambda^8$ divisible by four in the
[ground sample](SAMPLE.md), keeping $M\sim\lambda^{12}$.
Let $d_N$ be the maximum of the two measured slow
excitation densities in their own detuned vacua. Put
$z=2d_*(\tau)/\pi$. Define the error
$$
 \varepsilon_s=\lambda^{-2}+
   \max_\sigma\left(\|\psi_\sigma-F_\sigma\Omega\|
             +\|(L_0-\sigma z/2)\psi_\sigma\|\right).
$$
It is $O((1+\log\lambda)\lambda^{-3/4})$ by
[(121)](PRECISION.md). With $1/\lambda\le b\le1$ and
$P_b={\bf1}_{[0,b\gamma]}(G)$ we have
$$
 \|P_b Z Y_l(c)\psi_\sigma\|\le
 C\left(b+\frac{(1+\log\lambda)^2}{\lambda}
       +\sqrt{d_N}+\varepsilon_s+|\tau|(1+\log\lambda)\right). \tag{145}
$$
Here $Y_l(c)$ is the [paired cubic](CUBIC.md),
$2\le l\le\lambda$, $\|c\|_2\le1$, $|j|\le2N$
on its support. The left factor $Z$ is a slow
polynomial of bounded degree and norm in the same
interval with $\|\delta Z\|+\|\mathscr D_\sigma Z\|
\le C/\lambda$, including the identity. No stride
bound on $c$ is needed. The estimate uses a decaying
evolution separately on the pure creation and pure
annihilation terms.

## Smooth separation and a finite ring

Use the one-particle commutator matrix $D_\sigma$
of $\mathscr D_\sigma=\tau\delta_a-\sigma z\delta$
in the $u$ gauge. It is Hermitian, purely imaginary,
of range one, and in two-site Fourier blocks squares to
$$
               E(k)^2 I=16(z^2\sin^2 k+\tau^2\cos^2 k) I .
$$
This follows from the two symbols after (81), or by
the gauge which interchanges uniform and alternating
bonds. The positive spectral subspace gives creation
fields. Work on the line unless a ring is specified.

Let $w=\lambda^{-2}$, and choose a real smooth cutoff
$\chi$ zero on $(-\infty,1]$ and one on $[2,\infty)$.
For $\eta=\pm1$ define
$$
          S_\eta(t)=\chi(\eta D_\sigma/w)
                                 \exp(-t\eta D_\sigma),
                            \qquad 0\le t\le\lambda .
$$
The two matrices are conjugate. In each ordered cubic
in $Y_l(c)$ replace every field $u_j$ by the linear
field with coefficient vector $S_\eta(t)e_j$, leaving
all scalar factors intact. Denote the result by
$U_\eta(t)$. For real coefficients
$U_-(t)=U_+(t)^*$, since the factors of a common
energy sign anticommute and the scalar is imaginary.
We may split complex coefficients at the outset.

Let $L$ be the linear Wick part of $Y_l(c)$ in
the **massless** vacuum of sign $\sigma$, using the
line contractions. Its coefficient at each translate
is the opposite-offset expression of
[the one-particle calculation](CUBIC.md#both-free-states).
Write $V_\eta(t)$ for the linear field obtained by
applying $S_\eta(t)$ to its coefficient vector. We have
$$
             \|L-V_+(0)-V_-(0)\|\le Cw,
$$
since the Fourier multiplier of the offset difference
is bounded by $C|\sin k|$ uniformly in $l$ by the
$C/l$ bound on contractions. This also holds on each
folded pair, where the two sine moduli agree.

The above multipliers can be truncated to distances
$\lceil\lambda^3\rceil$ with error smaller than every
inverse power of $\lambda$, in absolute row and column
sum, also after one time derivative. To see it,
multiply the scalar function of energy by a smooth
fixed compact cutoff equal to one on the spectral
interval. Its derivatives of order $a$ are bounded
by $C_a\lambda^{2a}$. In Fourier inversion the integral
beyond frequency $cR$ is at most
$C_a\lambda^{2a}R^{1-a}$ by parts. Up to frequency
$cR$ the exponential series on the band matrix gives
an exponentially small entry at distance $R$ for
$c$ small. Sum these bounds over $R\ge\lambda^3$,
taking $a$ as large as needed. The same reasoning
compares line and antiperiodic ring entries inside
a region with this margin to the seam. All coefficient
sums lost by expanding a fixed number of fields on
polynomial intervals are at most polynomial. In
particular (142) is applicable to the evolved tests
below, with negligible errors including boundary
commutators.

## The remainder on the measured sign

We claim
$$
 \|(Y_l(c)-L-U_+(0)-U_-(0))F_\sigma\Omega\|
       \le C\left(\sqrt{d_N}+\lambda^{-1}
                              +|\tau|(1+\log\lambda)\right).   \tag{146}
$$
For real $c$ the remainder is odd and Hermitian, also
after a common conjugation-preserving truncation at
the above radius. The two signs of the truncated
cubic can equivalently be defined as a term and its
adjoint. Split the coefficients into consecutive
blocks of length $\lceil\lambda^4\rceil$, then separate
even and odd blocks. Within either family the
truncated supports are disjoint, so the squares add
by the CAR. It suffices to estimate one normalized
block and sum the squared estimates with its squared
coefficient norms as weights.

For a block we may pass to the normalized outcome
on the ring averaged over even translations, up to
the outcome probability and $O(\lambda^{-4})$ in
the squared estimate. Indeed all operator norms are
bounded by (130) and the linear multiplier estimate.
Translate the even square into the sample by even
shifts of size $O(N)$. The sign measurement translates
by the same amount in the invariant state. Restoring
its position costs $O(N/M)$ since the norm change of
$D_*$ has this bound and the smooth functions of (77)
are operator Lipschitz here. For the latter extend
them smoothly with compact support and integrate
the Fourier representation using the first absolute
moment. The gauge sign under even shifts cancels in
the square. At most a fraction $O(\lambda^4/N)$ of
shifts cross the seam or its truncation margin.
All other shifts give the ring expression to
superpolynomial accuracy. The probability is bounded
below by (77). This comparison uses **one sign**
throughout. The massless linear coefficients can be
kept as on the line.

On the ring normal order the raw cubic in the
**detuned** vacuum of that sign. The linear part
differs from $L$ in operator norm by at most
$C(|\tau|(1+\log\lambda)+(1+l)/N)$ by the harmonic
sum of [(127)](LONGER.md) and the massless grid error.
Here each contraction multiplies just a shifted
coefficient vector with bounded Euclidean norm.
The pure normal cubics with three creators or
three annihilators are the terms with the sharp
corresponding projections in all three slots.
Subtracting $U_\eta(0)$ leaves a sum of pure terms
with at least one slot in $E\le2w$. Their vacuum
vectors and those of their adjoints have norms
$O(\sqrt{w+1/N})$. In fact each restricted site
column has that norm by the grid count. Before
antisymmetrizing the three-index tensor, drop the
other two projections as contractions and use
orthogonality in one of these slots to sum
$|c_j|^2$. The mixed normal cubics kill the vacuum
in both orders.

Here is the estimate needed in passing from the vacuum
to the measured state. For any one of these normal
cubic sums $T$ with a fixed number of creation fields,
write $\varphi$ for the averaged outcome and $\omega$
for its vacuum. Then
$$
              |\varphi(\{T^*,T\})-\omega(\{T^*,T\})|
                                         \le C d_N .           \tag{147}
$$
The fields in each slot are projected site columns,
possibly shifted and with the smooth cutoff or its
complement. Their synthesis norms are bounded, so
each scalar cross contraction between the $j$ and $k$
groups has matrix norm $O(1)$. Every annihilator
column acting on a vector for $\varphi$ has norm
$O(\sqrt{d_N})$. Indeed the sum of the squared norms
is at most a constant times the excitation count
by the synthesis bound, and the individual estimate
follows by even translation invariance as in (110).

Normal order the two products by CAR. Terms without
cross contractions cancel since both words are odd.
Fully contracted terms give exactly the vacuum scalar.
Each other term has at least one scalar cross
contraction. Its residual normal word has equal
numbers of creators and annihilators, with one or
two fields from each position. Choose a creator
from one position and an annihilator from the other,
which is possible by these counts. Move them to
the left and right endpoints within their respective
types. If four fields remain, sort the middle pair
to place the same positions together. A scalar
contraction introduced here leaves the endpoints.
In each case the resulting expectation has Gram
bound $C d_N$ by splitting between positions,
since each endpoint contributes $O(\sqrt{d_N})$.
Extra scalar contractions have bounded Gram bound.
Apply [(111)](GRAM.md) with the first cross matrix
and test against the coefficient vectors. This proves
(147), including the case with the positions reversed.
Using $T^*T\le\{T^*,T\}$ on each of the finite list of
normal sums now proves (146).

## Integrating the two pure parts

For either $T_\eta(t)=U_\eta(t)$ or $V_\eta(t)$,
$$
 \partial_t T_\eta=-\eta\mathscr D_\sigma T_\eta,\qquad
 \|T_\eta(t)\|\le\frac C{1+t},\qquad
 \|\delta T_\eta(t)\|\le\frac C{(1+t)^2}.                       \tag{148}
$$
The equation follows from the derivation rule.
For the linear estimate use the multiplier bound
$C|\sin k|$ above and $E(k)\ge c|\sin k|$.
The alternating derivative costs one more factor
$O(|\sin k|)$ in each folded block. For the cubic,
each slot has synthesis norm at most one and
individual column norm at most $C(1+t)^{-1/2}$ by
integrating $e^{-2tE(k)}$. In the anticommutator
proof of [(130)](ROTATED.md), the first cross
contraction has bounded matrix norm and each of
the other four columns contributes its individual
norm to the Gram estimate. Thus the squared norm
is $O((1+t)^{-2})$. On differentiating a slot by
$\delta$, both its synthesis and individual bounds
gain an extra factor $C/(1+t)$ by the same multiplier
estimate. This proves (148).

Put $A=1/b$. For $0\le t\le A$ differentiate
$$
          e^{\eta tG/\gamma}P_b ZT_\eta(t)\psi_\sigma .
$$
The exponential on this subspace has norm at most
$\exp(1)$ for either sign. Use (142) and cancel the
derivative of $T_\eta$. The response error after
integration is at most
$C\log(2+\lambda)\log(1+A)/\lambda$ by (148).
The incoming generator costs $O(\lambda^{-2})$
times the integrated norm and the derivative of
$Z$ costs $O(\log(1+A)/\lambda)$. Finally the sign
replacement costs at most
$$
 C\varepsilon_s\int_0^A
     \left((1+t)^{-2}+\lambda^{-1}(1+t)^{-1}\right)dt
                                 \le C'\varepsilon_s .
$$
At the upper endpoint the vector has norm $O(b)$.
This bounds each pure part at time zero. Use (146)
on the remaining Hermitian error, dropping $P_b Z$
and replacing the incoming vector by $F_\sigma\Omega$
there. All operators in this replacement have bounded
norm. The linear remainder $O(w)$ is also covered.
This proves (145) for all bounded detunings.

Codex GPT-6, 2026-12-19. Analytic proof, no independent review.
Run `python3 balanced.py` with NumPy from this folder
for [finite algebra checks](balanced.py) of the dispersion,
the sharp Wick split and both decaying evolutions.
[Output](balanced.txt), under a second locally.
