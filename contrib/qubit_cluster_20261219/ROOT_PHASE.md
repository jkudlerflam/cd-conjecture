# Removing the phase average on the longer qubit intervals

**[Proved.]** Under the assumptions of [the square-root count law](ROOT_COUNT.md),
set $Z=\sqrt{\log(1/\lambda)}$. For $1\ll R\ll Z$ the physical
state itself has the trace and entropy conclusions there provided
either
$$
 t\ge\lambda^\eta\quad\text{for sufficiently small fixed }\eta>0,
 \qquad\text{or}\qquad
                  |k|Z^{3/2}/(\lambda\sqrt R)\longrightarrow\infty .
                                                                    \tag{SP1}
$$
In particular $\liminf |k|Z/\lambda>0$ suffices even in ground
states. For fixed positive $R$ the tilt argument also gives
number averaging for $|k|Z^{3/2}/\lambda\to\infty$ in these
regimes. The hypothesis on $|k|=O(\lambda)$ is retained. At
zero tilt and temperature the unaveraged conclusion is open
in the occupied regime.

For three consecutive physical intervals of scaled lengths
$x,y,z$ diverging in fixed positive ratios, put $R=x+y+z=o(Z)$
and assume (SP1). In the two regimes of (SC1),
$$
       I(1:3\mid2)=
          \frac a2\log\frac{(x+y)(y+z)}{y(x+y+z)}+o(1).
$$
This follows from the same four interval entropies as in
[the mixture calculation](MIX_THIN.md#states-and-adjacent-intervals).
The logarithm comes from count fluctuations in the dilute limit.
There is no fixed-coupling conformal claim.

## A swap that also handles overlapping intervals

The thermal proof is [unchanged](CUBE_SPIN.md#projection-on-the-larger-interval).
For tilt write $J=\lfloor R/\lambda\rfloor$ and $\gamma$ for
the constant-mode marginal on $J$ physical sites in the moving
gauge. Write $\gamma_\theta$ for its number rotation.
We claim, uniformly on $|\theta|\le 2\pi$, that
$$
 \|\gamma-\gamma_\theta\|_1
      \le C(Z^{-1/2}+\sqrt{h|\theta|}+h|\theta|),
                 \qquad h=\lambda\sqrt R/(|k|Z^{3/2}).         \tag{SP2}
$$
The microscopic comparison costs less than $Z^{-1/2}$ on the
given interval, so first work in the gas after quartet rotation.

For displacement $T>0$ enclose both intervals in a parent of
$sJ_1$ sites, choosing $s$ a multiple of the largest permitted
dyadic size in [the pressure proof](ROOT_PRESSURE.md). Then
$s\le C(Z+\lambda T)$ since $R\le Z$. Above a sufficiently
large fixed multiple of $s$ the parent count has probability
$O(1/Z)$ by that proof and Jensen on the parent tiling.
If $T\ge J$, swap the intervals sitewise. If $T<J$, swap just
the two **nonoverlapping end pieces**, pairing sites at distance
$J$. This permutes the sites of the first interval onto the
second, leaving the overlap fixed. It therefore transports the
normalized constant mode exactly. It need not transport all
the modes in their original order.

Use the [swap parity estimate](SWAP.md#from-a-one-particle-difference-to-a-many-site-swap)
on the low-count sector of the parent, which is preserved by
this permutation. As in [the restricted telescoping proof](RESERVE.md#restricting-the-count-before-telescoping)
a segment of length $D=\max(J,T)$ crosses at most $Cs J_1/Z$
near edges on this event. Keeping the actual length $D$ on far
edges, the squared marginal trace cost is at most
$$
 C\left(Z^{-1}+\min(J,T)
       \left[d+D^2 D_Z+D (sJ_1/Z)m\right]\right).
$$
Indeed the near and far sums each use Cauchy-Schwarz with the
respective edge count. Their translation means after dropping
the event are bounded by $C m$ and $D_Z$. The high-count part
uses the trivial swap norm. By [the new gradient estimate](ROOT_PRESSURE.md)
$D_Z\le C\lambda^3/Z^3$ and $m\le C\lambda^3/Z^2$.
With $u=\lambda T$, $D\le sJ_1$ and $\min(J,T)D=JT$ this gives
$$
                    C\left(Z^{-1}+R u(Z+u)/Z^3\right).
$$

Choose $T$ a nonnegative multiple of four approximating
$|\theta|/|k|$ to within four. For zero displacement there is
no swap cost. As in [the angle comparison](CUBE_SPIN.md#angle-dependent-costs-for-the-ground-state-argument)
the gas translation phase gives the desired rotation up to
sign and a residual angle of at most $4|k|$. Its trace cost
is $O(\sqrt{R |k|})$ by the mean. Since
$R u/Z^2\le\sqrt{R/Z}\, h|\theta|+O(R\lambda/Z^2)$,
this proves (SP2).

## Returning to the physical state and entropy

The [binary angle argument](CUBE_SPIN.md#entropy-without-a-logarithmic-loss-in-the-tilt)
on the **one mode** now gives an entropy increase at most
$$
 C\left(Z^{-1/4}\log Z+h^{1/4}+\sqrt h+(R/Z^4)^{1/4}\right).
$$
Use (SP2) down to angle intervals of width $O(Z^{-4})$
and the mean-count bound for finer subdivisions. The mode
here has finite support in counts through $J$. Under (SP1)
this increase vanishes, and the trace distance from the
averaged marginal vanishes by integration.

By [the orthogonal-mode estimate](WEIGHTED.md), before and
after averaging the orthogonal entropy vanishes (the mode
count bounds are unchanged by number rotations). The entropy
triangle inequality gives the same conclusion for the
full interval entropy difference. By [the projection argument](ROOT_COUNT.md#entropy-at-a-growing-mean)
the orthogonal vacuum has probability $1-o(1)$, so replacing
the joint state by its constant-mode marginal times that
vacuum costs $o(1)$ in trace norm by purification. This
transfers the trace conclusion too.

Codex GPT-6, 2026-12-19. Analytic proof. No independent review.
