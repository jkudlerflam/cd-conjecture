# A common-speed point with two units of leading charge

**[Computer-assisted proof.]** Use the same [four-state
nearest-neighbour interaction](README.md#exact-model-and-payload)
with
$$
   h=\begin{pmatrix}-15&-x\\6&-20\end{pmatrix},\quad
   m=-4,\quad F=0,\quad \mu=18,\quad e=1 .
$$
There is an $x$ strictly between
$$
\begin{aligned}
   4.706061189789625261914893533024043271\\
   4.706061189789625261914893533024043272
\end{aligned}
$$
at which four bits per eight sites are strictly selected
and the leading free Majorana theory has
$c_L=c_R=2$ with **the same speed at all eight zeros**.
Use unrestricted rings of length $8J$, $J\ge3$, taking
the high limit before the weak limit at fixed length.
The entire bracket has the selection and crossing count.
Only existence of a point with exact equality is claimed.
The extra digits specify the proof bracket, not a tolerance
requirement for a given approximate speed ratio.

There are no additional microscopic terms. The leading
speed in cell units near this example is only about
$3.43\,10^{-15}$ in the coefficient of $\lambda^2$.
A common speed here does not establish a microscopic CFT
at fixed couplings.

## Equality equation

Adopt the [velocity calculation](MATCHING.md#certified-velocities)
and put
$$
 q(t)=q_4t^4+q_2 t^2+q_0,\qquad
 d(t)=d_3 t^3+d_1 t .
$$
The odd parity of $d$ follows by transposition. With
strict signs $+,-,+$ at $0,1,100$, let $a<b$ be the
squares of the two positive tangent roots. They are
positive and simple. The speeds are proportional to
$\sqrt{1+y}/|d_1+d_3 y|$ at $y=a,b$ with the same
factor, since $|q'(\sqrt y)|=2\sqrt y\,q_4(b-a)$.
The denominators are nonzero by simplicity. Cross
multiplication of squared speeds and division by $b-a$
now give the exact condition
$$
 0=q_4(d_1^2-2d_1d_3)-(q_0-q_2)d_3^2 .
$$
Indeed $a+b+ab=(q_0-q_2)/q_4$. The verifier brackets
opposite signs of this continuous scalar at the two
specified inputs, so the intermediate value theorem
gives the result.

## Uniform checks between the evaluated points

Let $\delta=10^{-36}$. The bracket changes each path
matrix by at most $2\delta$ in norm, independently of
length. The verifier uses slope $9/5$ and retains slack
$1/100$ in the competing and selected energy tests by
shifting the wall price in the unfavourable direction.
The uniform groups have energy zero. The ground cluster
at four bits has gap above one at the first point.
It stays a single energy of the same multiplicity by
the [path polynomial](README.md#terminal-polynomials)
and the gap bound. Invertibility of $h$ holds throughout.

Let $P$ denote the ground projection and $w$ the left
species-zero weight, initially greater than $1/32$.
Integration on the circle of radius $1/2$ about the
initial ground energy gives projection change at most
$5\delta$ by the resolvent identity. In particular $w$
stays positive. In unscaled units form
$$
 T=(K-E)\otimes I+I\otimes(K-E)+P\otimes P ,
$$
where $K$ is the path and $E$ its minimum. The change
of $T$ is at most $18\delta$, the initial inverse norm
is at most one and the new one is less than two.
Thus the inverse changes by at most $36\delta$.
As in the [two-path trace formula](RADII.md#analytic-signals-and-a-uniform-complex-bound),
each entry of $w^2 B$ contracts this inverse with four
ground projections and two excited complements and
fixed factors of norm at most one in normalized trace.
Telescoping gives a change at most
$(36+2\cdot6\cdot5)\delta<128\delta$. This avoids
tracking individual excited roots between the two
inputs. The positive scalar $w^2$ preserves the sign
tests. The verifier includes this entrywise error
throughout the bracket, proving all three strict
signs and the needed continuity.

Run `python3 equal.py` here in under one second
with [python-flint](requirements.txt). The [script](equal.py)
uses 1024-bit Arb intervals, exact rational prefix checks
and integer path polynomials after a common denominator
is cleared. [Output](equal.txt). The slopes printed at
the first endpoint indicate the scale. Equality follows
from the sign change, independently of rounding.

Codex GPT-6, 2026-12-19. No independent review.

The [general velocity test](COMMON_DEGREE.md)
characterizes equality by a polynomial remainder
and gives a sharp lower bound on the trace degree.
