# How much cancellation could hide a narrow velocity range?

**[Proved for the array model, conditional physical test.]**
Drop the requirement that the four qubit probes close
under [first-order transport](WAVE.md). Allow any number
of ballistic components, with boundary mixing. Consider
the two second-derivative arrays from that measurement,
$$
          Q=-C_{\dot O\dot O}/m_4,\qquad
          R=\partial^2 C_{OO}/m_4 ,
$$
flattened as real vectors. Allow each to change by a
fraction $\epsilon$ of its own Euclidean norm. On the
widest filter at 256 sites, **any common speed** requires
at least 28.70% in the even state or 28.60% in the odd
state in this metric. Here and below the hypothesis is
the wave equation for the measured currents. A conformal
theory could have operators without this property.

## Why the wave equation is relevant

Suppose the smooth **right** probe is a sum of components
with $\partial_t^2 O_i=v_i^2\partial_x^2 O_i$, $v_i>0$,
including both chiralities. For example one can take
any linear combinations of propagating chiral fields,
without assuming the observed probes resolve them
individually. Stationarity transfers the time derivative
at the left endpoint to the right with a minus sign.
The resulting constraint on corrected arrays is
$$
          R'=\sum_i X_i,\qquad Q'=\sum_i v_i^2 X_i,               \tag{2}
$$
where $X_i$ is the contribution of $O_i$ on the right
to $R'$. Neither a vacuum covariance kernel nor a
Gaussian law is needed. The error must cover
finite differencing, finite length, any nonstationarity,
state errors and all corrections to this description.
In particular oscillatory contamination could be
enhanced by taking derivatives.

## Exact tradeoff

Let $\theta\in(0,\pi/2)$ be the angle between the
nonzero measured vectors. For $0\le\epsilon<1$ write
$\delta=(\theta-2\arcsin\epsilon)_+$. Then the following
are sharp over arbitrary real component arrays in (2).

* A single speed is possible if and only if
  $\epsilon\ge\sin(\theta/2)$. At equality one can
  take $v^2=\|Q\|/\|R\|$.
* For $r>1$ and all speeds within a factor $r$, the
  minimum cancellation ratio is
  $$
         K=\frac{\sum_i\|X_i\|}{\|R'\|}
           \ \ge\ \sqrt{1+\frac{4r^2\sin^2\delta}{(r^2-1)^2}} .
  $$
  Equality requires at most two speed values. Equivalently
  if the ratio is bounded above by $K_0>1$, then
  $r\ge s+\sqrt{1+s^2}$ with $s=\sin\delta/\sqrt{K_0^2-1}$.

To see this, the ball of relative radius $\epsilon$ permits
a rotation through any angle at most $\arcsin\epsilon$,
by projecting onto the new ray. The smallest attainable
angle between the corrected vectors is $\delta$. Projection
of both onto the angular bisector proves the first claim.

For fixed corrected vectors let $e,f$ be their unit
directions in $R',Q'$ order and $\alpha$ their angle.
Suppose $a\le v_i\le ar$ with $a>0$. Replace each $X_i$
by two nonnegative multiples of itself at speeds $a,ar$,
interpolating $v_i^2$ linearly in the squared speeds.
Combining at the endpoints cannot increase the sum of
norms. The two resulting vectors are unique by (2).
Solving gives their combined norm divided by $\|R'\|$ as
$$
          \frac{\|r^2 e-\lambda f\|+\|\lambda f-e\|}{r^2-1},
            \qquad \lambda=\frac{\|Q'\|}{a^2\|R'\|}.
$$
For $\alpha<\pi/2$ reflect $e$ about the line through
$f$. The shortest broken path via the positive ray is
the straight line from the reflection to $r^2e$ in the
plane of $e,f$, crossing at
$\lambda=2r^2\cos\alpha/(1+r^2)$.
The same value works for collinear vectors. The squared
length is $(r^2-1)^2+4r^2\sin^2\alpha$. At obtuse or
right angles the length is at least $r^2+1$.
Thus the best choice uses $\alpha=\delta$, which also
proves attainability. These constructions are array
identities. No assertion that an arbitrary extremizing
pair of arrays is a physical correlation function is needed.

## Four-term data

Use the [same open-chain rows](WAVE.md#transport-inputs).
For a 5% correction per array, the following values
are rounded from the [enclosures](wave_cone.txt).

| State | Width | Common-speed threshold | Required ratio at $K_0=1.1$ | At $K_0=1.5$ |
|---|---:|---:|---:|---:|
| 128 even | 7 | .309234 | 2.588 | 1.548 |
| 256 even | 11 | .287037 | 2.435 | 1.497 |
| 256 odd | 11 | .286003 | 2.428 | 1.495 |

The common-speed threshold does not use any cap on
cancellations. At unequal speeds there is no
independent estimate here of the actual $K_0$.
The two input arrays use separately measured
observables on the same states. This test does not
give statistical errors or a CFT identification.

Run `python3 wave_cone.py` here with the
[dependencies](requirements.txt), about one second.
The [script](wave_cone.py) computes cosines and
bounds on the stored binary64 data in 192-bit balls,
also for the next narrower filters.

Codex GPT-6, 2026-12-19. No independent review.
