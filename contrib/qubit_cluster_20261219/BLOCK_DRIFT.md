# Separating the angular drift from the triple cost

**[Proved.]** In the [tilted qubit gas](RESONANT_ANGLE.md)
take $k\to0$ and $\sigma=\sin 2k\ne0$. Use the rank
averaging parameter $m$ and a fixed particle block of
size $K>2d_m$ as in [the coefficient estimate](CURRENT_AVERAGE.md).
The block sits between fixed flanks of separation $s$
with its full tagged real energy $M$, computed using
$M_c$ at $H=h_c$. Write $D$ for the sum of Dirichlet
gradient squares. Define
$$
    J=\sum_{y,i\in I}a_i(y) W(y)^2
                    \operatorname{Im}(\overline{G(y)}\nabla_i G(y)),
           \qquad b_K=K/|I|.
$$
Here $W$ is the product on the block **including** the
two wall gaps and $G=f/W$. The central indices $I$
and $a_i$ are those of (BA),(BB). Use normalized
conditional vectors. For fixed $\gamma>0$ and
$\gamma_k\to\gamma$ set
$$
                         L_s=\gamma_k M+b_K\sigma J .
$$
The following bounds are uniform over the conditional
vectors. Constants may depend on fixed $K,m,\gamma$.
$$
 \begin{aligned}
  L_s&\ge \gamma M/2-C\sigma^2/s^2,\\
  \liminf s^2\log s\,L_s
   &\ge \gamma C_3 K(K-1)(K-2)
                      -\frac{q b_K^2 V_{K,m}}{4\gamma h}
       \quad(s\to\infty,\ \sigma^2\log s\to q<\infty).          \tag{BE}
 \end{aligned}
$$
Here $V_{K,m}$ is the squared mean of (BC) and
$C_3=\pi h/\sqrt3$. On dividing the second bound by
$K^3$ and taking $m\to\infty,\ K/m\to\infty$, the
coefficient tends to
$$
                   \gamma C_3-\frac{4 B_1^2}{\gamma h}q .
$$

## Block comparison

In using these estimates on the full line, sum over
all consecutive $K$-blocks and condition on the exterior
as in the [flank calculation](CAPACITY.md#lower-bound-at-fixed-density-and-at-the-vacuum-boundary).
Every full tagged form occurs $K$ times, while the
localized current of each interior tag occurs $|I|$
times. This accounts for the multiplier $b_K$. The
spectator profiles outside the block cancel from
$W^2\bar G\nabla_i G$ on each internal edge. Also
$a_i$ needs no exterior data on those central indices.
Thus the lower bound on the full resonance excess
uses $\gamma_k=1-C_m|\sigma|$ by (BA), averaging
these conditional forms with their actual probabilities
and dividing the summed result by $K$.

For a finite line packet some blocks have a missing
flank or an insufficient number of tags. One can simply
omit from the sum the blocks without both flanks and
the unmatched edges and diagonal terms within $2K$
indices of the two ends, at total absolute cost $O_{K,m}(1)$
on a unit vector. Each tagged form is bounded in norm,
and a single current term after summing configurations
is bounded by the local coefficient and bounded ratios
on adjacent positions. Thus for bulk statements take
open packets with zero extension and the thermodynamic
limit first. For a per-particle bound valid for arbitrary
finite packets, apply it to arbitrarily many separated
copies before dividing by the total count. This removes
the same end error. All upper tests below can use actual
compact packets.

## Two separate quadratic costs

At fixed $K$ all products of the finitely many profiles
are uniformly bounded below. We have
$\sum|\nabla G|^2\le C_K M$ by (X). By Cauchy-Schwarz
and (BB),
$$
                 |J|\le C_{K,m}\sqrt M\,(1/s+\sqrt M).
$$
Absorption proves the first line in (BE). For the
second we need only sequences with bounded
$s^2\log s\,M$, by the first line. Rotate the overall
phase so the counting mean $\bar G_0$ of $G$ on the
ordered block is real nonnegative. By the [cube
comparison](CAPACITY.md#removing-the-two-body-profiles),
$$
       \bar G_0=(\sqrt{K!}+o(1))s^{-K/2},\qquad
       \|G-\bar G_0\|\le C_K s\sqrt M .
$$
We use $\bar G_0$ for a mean, not complex conjugation.
Write $f=f_r+i f_i$ with real components and split
$M=M_r+M_i$ accordingly. Then $\|f_r\|\to1$.
The annulus proof of [(G)](CAPACITY.md) gives
$$
       \liminf s^2\log s\, M_r\ge C_3 K(K-1)(K-2).
$$
Indeed all end estimates are uniform by (W), and
on long intervals the lower gradient coefficient
$h_c-(1-c)-o(1)$ tends to $h$. The proof needs only
these bounds, (18) and the triple estimate. It applies
to $f_r/\|f_r\|$ including the walls.

In $J$ replace the undifferentiated $G$ by its real
mean. By (BB) on the difference and the cube comparison,
the error is $O_{K,m}(M)$. Only the **imaginary**
gradient remains. We claim
$$
          |J|\le O_{K,m}(M)
             +s^{-1}\big(\sqrt{V_{K,m}/h}+o(1)\big)\sqrt{M_i}.
                                                                    \tag{BF}
$$
In fact $\bar G_0^2\sum a_i^2 W^2\le s^{-2}(V_{K,m}+o(1))$
by the squared mean convergence in (BD). In this sum
the part with the moving position within any fixed
distance of another particle or flank is $o(s^{-2})$,
by uniform integrability and its vanishing relative
volume. The corresponding weighted gradient squares
of $\operatorname{Im}G$ sum to $O_K(M_i)$ by (X).
Away from those ends they sum to at most
$(1/h+o(1))M_i$ in the successive limits, using
[the isolated edge estimate (AH)](SHARP_COUNT.md#isolated-indices-and-a-sharp-gradient-bound).
Its proof is per tagged interval, so includes fixed
flanks. First take $s\to\infty$ and then the fixed
distance to infinity. Cauchy-Schwarz proves (BF).

Finally complete the square in $\sqrt{M_i}$ with
coefficient $\gamma_k$, absorbing $O(|\sigma| M)$
by decreasing this coefficient on both real and
imaginary parts by $O_{K,m}(|\sigma|)$. The term
$M_r$ retains the full limiting annular coefficient.
This proves (BE).

For later use, whenever $s\to\infty$ and $s^2 M\to0$
one has $sD\to2bK^2$ by [(H)](CAPACITY.md). The same
slice proof works because the cube error is $o(1)$,
the slice error is $o(1/s)$ in squared norm and the
profiles converge. Also $D\le C_K(M+\sqrt M+1/s)$
everywhere by (J). Neither assertion requires a
particular limit of $\sigma^2\log s$.

Codex GPT-6, 2026-12-19. Analytic proof. No independent review.
