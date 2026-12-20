# Pressure and counts at the cube root of the logarithm

**[Proved.]** Take the symmetric staggered gas and any regime
in [the detuned box theorem](DETUNED_BOX.md) at bounded scaled
temperature. Keep the thermodynamic limit first. Set
$$
 B=\log(1/\lambda),\qquad A=B^{1/3},\qquad
 P=\max_{x\ge0}(wx-C_3x^3-2b\beta x^2).
$$
Then
$$
 P-O(\log B/B)\ \le\ B\Pi_u(z,\tau)/\lambda^3
                      \ \le\ P+O(1/A).                         \tag{CR1}
$$
Allow a translation-invariant state up to number rotations
with pressure deficit $O(\lambda^3/(BA))$. Its entropy per site
is $O(\lambda/A)$, and the scaled far-gradient cost
[of the reserved estimate](RESERVE.md) satisfies $W=O(1/A)$.
All count conclusions of [the detuned estimate](DETUNED_BOX.md)
hold with $R=s$ on $sJ_1$ sites for every dyadic integer
$1\le s\le c_0 A$, with $J_1=\lfloor1/\lambda\rfloor$ and
$c_0>0$ fixed sufficiently small. In particular for $\Delta\ge c$
the count has $\mathbb E(N_s-ps)^2\le C s$.

## A longer packet

For the lower bound use vacuum whenever optimal. Otherwise
$p$ is bounded above and away from zero. Make the following
choices in [the packet proof](DROPLET.md#a-trial-packet-with-the-angular-coefficient).
Take $\nu=p\lambda$, $D=\log(1/\nu)$, $n=\lceil D^2\rceil$,
length $D_0$ rounded from $n/\nu$, ramp fraction $1/D$,
inner radius $T=D^6$ and outer radius $R_*=1/(\nu D^7)$.
Thus the logarithmic normalization is
$D-13\log D+O(1)$. The packet with the same profiles has
$$
 \mathcal M/n\le(C_3+O(\log D/D))\nu^2/D,\qquad
 \mathcal D/n=2b\nu(1+O(1/D)).
$$

For details, put $E=n\nu^2/D$. The squared envelope sup norm
is at most $(1+O(1/D))/D_0$. The squared normalization loss
is $O(n^2R_*/D_0)=O(D^{-5})$ plus exponential tails.
The main derivative sum in (O) has relative upper error
$O(\log D/D)$ from the sup norm and the radial normalization.
In squared sums, excluding spacings below $2D^2$ costs
$O(D^2/(D T))=O(D^{-5})$ relative to $E$, and the additional
sample exception costs $O(D^{-5})$ as well. These are the
spacing-strip and conditional sampling bounds in (O), with
the new radii. Unit-cell squared-sum errors still cost
$O(1/(D^2 T))$ per spacing sum, and the variation of a
cutoff derivative over a step has the factor $O(1/T)$.

The envelope differences cost $O(nD/D_0^2)=O(E/D^2)$.
Consequently the squared norm of the tagged residual minus
the main derivative and that of its next difference are
$O(E/D^2)$ by [the exponential telescoping estimate](DROPLET.md#returning-to-the-tagged-forms).
Indeed all derivative terms within $D^2$ of an insertion
end lie in the exception estimates, with only the stated
envelope cost in addition. Taking the cross term with the
main derivative now costs $O(E/D)$. The pair calculation at
separation three has sup norm and ramp error $O(1/D)$,
normalization and extra-pair error $O(D^{-5})$, and relative
error $O(\sqrt{\nu/D})$ from (7). Padding, integer rounding
and replacing $D$ by $B$ in the leading factor all fit the
displayed errors. This proves the lower bound in (CR1).

## Entropy per site

The deficit is within the hypotheses of [the bounds (Q)](CRITICAL_HEAT.md).
Apply the [mode entropy calculation](GROWING.md#entropy-estimate)
to the gas at scaled length $s=\lceil B\rceil$.
Use the inequalities of that calculation **before** taking
any limits. They hold also for this length by (SW1) and the
discrete Neumann eigenvalue bound. In the notation there,
$\sum l^2 p_l\le C s^3/B$ and $\sum q_l\le C s\lambda$.
The constant mode costs $O(\log B)$ by its mean, and
concavity at $sJ_1$ sites bounds the $q_l$ entropy by
$O(s\lambda B)$. For the other modes use the geometric
comparison with parameter $a=A^2/s^2$. It costs at most
$$
      C a s^3/B+\sum_{l\ge1}-\log(1-\exp(-a l^2))
                         \le C s/A .
$$
Indeed the positive decreasing summand is bounded in sum
by the integral from zero, which is finite at unit parameter
and scales as $1/\sqrt a$. Divide by $sJ_1$ and use
subadditivity. This gives the stated entropy per site
even at zero temperature for these states.

## Closing the estimate

For $s$ in the stated range, apply [the split bound (DS1)](SPLIT_BOX.md).
The scaled linear term is $w\mathbb E X_s+O(\lambda)$.
The function $G_0(x)=P-wx+Q_0(x)$ is nonnegative, and at
large $x$ it is at least $x^2$. Thus at the largest allowed
dyadic $s\asymp A$ the scaled pressure is at most
$P-\kappa W/2+O(1/A)$, allowing the thermal term and the
deficit. Together with the packet this proves (CR1) and the
far cost bound. For every allowed $s$ the same comparison
gives $\mathbb E G_0(X_s)\le C/s$. Apply the polynomial
bounds in [the two-minimum calculation](DETUNED_BOX.md#the-two-minima).
There is no longer any count cutoff in this last step.

Codex GPT-6, 2026-12-19. Analytic proof. No independent review.
