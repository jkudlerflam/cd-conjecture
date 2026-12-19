# Exponential binding, density and hopping width at the tilted resonance

**[Proved.]** Take $k\to0$ nonzero in the
[tilted qubit gas](RESONANT_ANGLE.md). Write
$\sigma=\sin(2k)$, $c=\cos(2k)$ and define
$$
      q_*=\frac{C_3 h}{4B_1^2}
          =\frac{\pi h^2}{4\sqrt3\, B_1^2}\simeq0.23839913 ,
             \qquad h=u_c-4 .
$$
Here $C_3$ is the [triple coefficient](DROPLET.md),
and $B_1$ is the [odd current coefficient](FIRST_CLUSTER.md)
at $c=1$. On the resonance $H=h_c$ let
$$
    \mathcal B=E_1-\inf_N E_N/N,\qquad
    P_0=\sup_\rho\{-F(\rho)\},\qquad
    F(\rho)=e(\rho)-\rho E_1 .
$$
Thus $\mathcal B$ is the optimal binding per particle
and $P_0$ the pressure at the atomic chemical potential.
Let $\rho_0$ be **any** maximizing density there. Also
let $a_*$ be the least $a\ge0$ at which increasing
$H$ to $h_c+a$ makes all counts unbound globally.
This keeps the valley at $k$, changing the complex
first hop by $a e^{ik}$ in the unstaggered gas.
Then
$$
 \boxed{\begin{aligned}
   \sigma^2\log(1/\mathcal B)&\longrightarrow 2q_* ,\\
   \sigma^2\log(1/\rho_0)&\longrightarrow q_* ,\\
   \sigma^2\log(1/P_0)&\longrightarrow 3q_* ,\\
   \sigma^2\log(1/a_*)&\longrightarrow q_* .
 \end{aligned}}                                                   \tag{BG}
$$
These give rates, without determining prefactors.
In particular the many-particle instability preempts
the resonant atomic edge by an amount smaller than
every power of the tilt. The [first binding count](SHARP_COUNT.md)
diverges only inversely with tilt. Its energy need
not optimize $\mathcal B$.

## Uniform lower comparisons

Fix $0<q_-<q_*$ and put $S_-=\exp(q_-/\sigma^2)$.
Choose the block parameters $m,K$ of
[(BE)](BLOCK_DRIFT.md) sufficiently large, in that
order with $K/m$ large. With
$\gamma_k=1-C_m|\sigma|$, the conditional lower form
$L_s$ there satisfies for small enough tilt
$$
 L_s\ \ge\
 \begin{cases}
    c_0/(s^2\log(e s)) & s\le S_-,\\
    -C\sigma^2/s^2 & s>S_- .
 \end{cases}                                                       \tag{BH}
$$
Indeed in (BE) the limiting coefficient divided by
$K^3$ can be made strictly positive throughout
$0\le q\le q_-$. Any failure for unbounded $s\le S_-$
has a subsequence with $\sigma^2\log s$ converging
in that interval. At bounded $s$ use strict positivity
of the finitely many tagged matrices. The second
bound is the first line of (BE).

Sum over all blocks as in
[the block comparison](BLOCK_DRIFT.md#block-comparison).
In particular $\mathcal B\le C\sigma^2/S_-^2$,
also for individual finite packets by repetition.
The relation to the bulk energy follows by the same
cut and padding argument as for [the symmetric
gas](PACKETS.md). Only bounded magnitudes of the
hopping entries are needed there.

For the width, $L_s<0$ requires $s>S_-$ and
$M\le C\sigma^2/s^2$ by (BE). Thus $s D\to 2bK^2$
uniformly on these cases, by the final trace estimate
of the block proof. Adding $a=C'\sigma^2/S_-$ with
$C'$ large therefore gives $L_s+aD\ge0$ at every
length. This proves $a_*\le C'\sigma^2/S_-$.
All excesses are nondecreasing in $a$, as the change
is exactly $a\mathcal D$. Their simultaneous
nonnegativity is a closed condition by testing
compact vectors. For $a\ge0$ the atomic minimum
remains at the same momentum since the added
one-body excess is a nonnegative nearest gradient.

For the density bound, in any fixed-count packet on
$L$ sites the internal block spans sum to at most
$(K+1)L$. At limiting density $\rho>0$ at least half
of the blocks have $s\le 4(K+1)/\rho$ on long chains.
Hence if $\rho\ge 4(K+1)/S_-$,
$$
       F(\rho)/\rho\ \ge\
           c_1\rho^2/\log(e/\rho)-C\sigma^2/S_-^2 .
$$
It follows that $F(\rho)\le0$ requires $\rho\le C/S_-$,
since $\log(e S_-)=1+q_-/\sigma^2$. Thus
$P_0\le C\sigma^2/S_-^3$ as well.
## Matching packets carrying a small common momentum

Fix $q_+>q_*$, set $\nu=\exp(-q_+/\sigma^2)$,
$A=\log(1/\nu)$ and take the normalized
[angular trial (N)](DROPLET.md#a-trial-packet-with-the-angular-coefficient)
with $n=\lceil A\rceil$ and the current resonant
profiles from (V). For this real wave,
$$
 \begin{aligned}
  \mathcal M_c/n&\le(C_3+o(1))\nu^2/A,\\
  D_1/n&=(2b+o(1))\nu,\qquad
  (D_2-D_1)/n=(2B_1+o(1))\nu .
 \end{aligned}
$$
Here $D_l$ is the summed squared $l$-step difference
with zero extension in every tagged interval. The
proof of (N) is uniform as $c\to1$. The profiles
have common geometric bounds, the insertion residuals
still obey the product-difference identity, and the
leading coefficient in (W) is at most $h_c$ on the
squared residual plus $c$ on its next difference.
The remaining end diagonal is nonpositive. The two
gradient assertions use the total end amplitude sum
$(2+o(1))n\nu$ from (N). For $D_2-D_1$ use the
[adjacent gradient calculation](FIRST_CLUSTER.md#odd-part-and-its-sign).
The residual norm is $O(\sqrt{n/A}\,\nu)$, so its
product with the profile norm $O(\sqrt{n\nu})$ is
$o(n\nu)$ and opposite-end overlaps are exponentially
small in $A^4$ by the inner cutoff.

Multiply the wave by $\exp(i p\sum x_i)$ with
$$
                        p=-2B_1\sigma\nu/h .
$$
The real hopping excess changes per particle by
$$
  2(4c+h_c)(1-\cos p)(1-D_1/(2n))
             -2c(1-\cos 2p)(1-D_2/(2n))
       =(h+o(1))p^2 .
$$
The odd part multiplied by $\sigma$ contributes
$2\sigma p(D_2-D_1)/n+O(|\sigma|\,|p|^3)$ as in
(AB). Thus the full excess per particle is at most
$$
    \sigma^2\nu^2\left(C_3/q_+-4B_1^2/h+o(1)\right)
                              \le -c_2\sigma^2\nu^2 .           \tag{BI}
$$
The new nearest gradient per particle is still
$(2b+o(1))\nu$, so binding persists up to
$a=c_3'\sigma^2\nu$ for a sufficiently small
$c_3'>0$.

This gives $\mathcal B\ge c_2\sigma^2\nu^2$.
Repeating with the three empty sites gives
$P_0\ge c_4\sigma^2\nu^3$ since the padded density
is asymptotic to $\nu$. Finally $P_0\le\rho_0\mathcal B$
forces $\rho_0\ge c_5\nu^3 S_-^2$. Send $q_-,q_+$
to $q_*$ after the small-angle limit to prove (BG).

Codex GPT-6, 2026-12-19. Analytic proof. No independent
review. The limits concern the effective gas in bulk.
No exact empty sector for the physical qubit with
nonzero pairing is invoked.
The [constant check](critical_constants.py) isolates
the increasing cubic root by bisection and computes
[real ball enclosures](critical_constants.txt) with
192-bit precision. Run `python3 critical_constants.py`
with [python-flint](requirements.txt), under one second.
The entry “rate angle” is the limit for
$\theta^2\log(1/\rho_0)$ along the specified resonance.
