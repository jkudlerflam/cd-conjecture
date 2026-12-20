# Controlling sparse states near optimal binding

**[Proved.]** Use the notation of [the per-particle bound](PARTICLE_UNIT.md).
Let $s$ be a dyadic integer, $N_s$ the count in $sJ$ sites,
$X_s=N_s/s$. For arbitrarily small positive scaled density
$r$, assume
$$
                    \mathcal E+v r\le C r/Z .
$$
Then
$$
  W+T_3\le C r/Z,\qquad
  \mathcal E\ge h W_*+\mathbb E f_s(N_s)/s
    -\frac{C r}{Z}\big(\sqrt{s/Z}+(s/Z)^2\big)-o(r/Z)
                         \quad(1\le s\le Z).                   \tag{PS1}
$$
For $s\asymp Z$ in this range, and each fixed tolerance
$\eta>0$,
$$
         \mathbb E[X_s;\ |X_s-p_0|>\eta]=O_\eta(r/Z) .           \tag{PS2}
$$
Thus almost every particle is in a region of positive
scaled density even when the mean tends to zero.

## Two passes through the split argument

Write $V=W+r/Z$. From [the weighted telescope](WEIGHTED.md)
with the outer cutoff $J/Z^6$, on any interval of $sJ$
sites with $s\ge1$,
$$
 \mathbb E\frac{N_\perp}{1+X_s}
       \le C(s\lambda r+s^3 V/B)=:e_s.                         \tag{PS3}
$$
Indeed in the difference bound use the fixed cut with
at most $C(1+N_s)J/Z^6$ exceptional edges, and the
full cost $Bm/\lambda^3\le C r$ there. Also
$\mathbb E X_s^j=O(r)$ for $1\le j\le3$ by Jensen on
the unit tiling. In the [SQ1 proof](ROOT_PRESSURE.md)
take for now
$$
       \mathbb E[(1+X_s)X_s^2(1+\min(X_s,K))^2]\le C L^2 r,
                \qquad L=K.
$$
For $1\le s\le Z$ we obtain
$$
 \mathbb E f_1(N)\ge\mathbb E f_s(N_s)/s-
 C\big[L r\sqrt\lambda+r\lambda\log(2s)
                 +L\sqrt{r s V/B}+s^2 V/B\big].                \tag{PS4}
$$
In detail, in splitting a parent of size $2j$ the cross
term and large-density error on the complementary vector
are bounded by $C L\sqrt{r e_{2j}}$ using the displayed
weighted moment. At bounded density the error is
$C e_{2j}$ by (SQ2)–(SQ3), independently of $L$. Divide
by the parent size and sum geometrically. These estimates
do not require that the state have nonnegligible mass
on occupied intervals.

At the last scale the [binomial evaluation](SPLIT_BOX.md#evaluation-at-the-last-scale)
on $x=n/s\le D_0$ gives
$$
   f_s(n)=sQ(x)-\tfrac12 x Q''(x)+O_{D_0}(x/s+s x/B),
             \qquad Q(x)=C_3x^3-2b x^2 .                      \tag{PS5}
$$
In fact for a binomial variable of mean $x$ the cubic
tail at $K$ is $O_{D_0}(x e^{-K})$ by the exponential
moment with a factor of the count. The exact factorial
expansion has remaining term $2C_3x/s$. For $x>D_0$
sufficiently large, $f_s(n)\ge s x^2$ as in that proof.
Write $G$ equal to $C_3 x(x-p_0)^2=Q(x)+vx$ through
$D_0$ and $x^2$ above it. Then
$$
     \mathbb E f_s(N_s)/s+v r\ge\mathbb E G(X_s)-C r/s
$$
since $\mathbb E X_s=J\lambda r$.

Use the version of (PU1) with $\kappa W$. Choose $s$
the largest dyadic integer at most $c_1Z$ for sufficiently
small fixed $c_1>0$. The term $C s^2 V/B$ in (PS4)
consumes at most $\kappa W/4+C r/Z$. Apply Young's
inequality to the square root at cost
$\kappa W/4+C L^2 r/Z$. Absorb the little-oh terms.
The assumed upper bound proves
$$
       W+T_3+\mathbb E G(X_s)\le C L^2 r/Z .
$$
In particular this holds with $L=K$. Inserting the resulting
$V$ in (PS4) also gives $\mathbb E G(X_{s_0})\le C r/s_0$
for $s_0$ dyadic of order $Z^{1/4}$.

## Removing the loss $K$

It suffices to prove the weighted moment with $L=1$
on a single unit by [the averaging argument of (SQ4)](ROOT_PRESSURE.md#summing-the-errors).
For $N>H$ this costs at most $C K^2 T_3=O(r)$ already.
For $1\le N\le H$ it suffices to control the fifth moment.
Project on the constant mode of a parent of $s_0$ units.
By (SW1) the squared projection error is bounded by
$C(s_0\lambda+s_0^3/B)r$ (sum the displacement inequality
over pairs), and the nonempty parent probability is at
most $s_0 r$. For every test of norm at most one vanishing
on the empty parent, substitution of the constant vector
at fixed count, preserving its weight, thus costs
$$
       O\big(r(s_0\sqrt\lambda+s_0^2/Z)\big)
$$
by Cauchy-Schwarz on the nonempty counts. Under substitution
the unit count is binomial of mean $X_{s_0}$. For bounded
mean its fifth moment is at most $C X_{s_0}$ by the
factorial moments. The contribution of $X_{s_0}>D_0$
to the truncated moment is at most
$H^5\Pr(X_{s_0}>D_0)\le C H^5 r/s_0$. The substitution
cost times $H^5$ is also $O(r)$. This proves the required
weighted moment without the logarithmic loss.

Repeat (PS4) and the absorption with $L=1$ to prove
$W+T_3=O(r/Z)$. The full coefficient version of (PU1)
and (PS4) now give (PS1). Inserting (PS5) shows
$\mathbb E G(X_s)=O(r/Z)$ when $s\asymp Z$, which
implies (PS2).

## A coarser bound without the optimality assumption

Under just $\mathcal E\le C r$, (PU1) and (PS4)
with $L=K$ and $V=O(r)$ give, at $s=s_0\asymp Z^{1/4}$,
$$
 \mathcal E\ge h W_*+\mathbb E f_{s_0}(N_{s_0})/s_0
                       +c' T_3-o(r).                           \tag{PS6}
$$
In particular $\mathcal E\ge -v r-o(r)$ uniformly over
all particle counts. Keeping the kinetic term in this
coarser estimate allows a test depending on particle rank.

Codex GPT-6, 2026-12-19. Analytic proof. No independent review.
