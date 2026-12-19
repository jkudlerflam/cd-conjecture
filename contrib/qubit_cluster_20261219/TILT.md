# Three particles bind while every pair is unbound globally

**[Proved, computer-assisted examples.]** Tilt the hop in the
[symmetric effective gas](README.md) so the dispersion is
$$
     e(k)=2a\cos k+2b\sin k+2\cos(2k),\qquad
     a=(4+h)t,\quad b=hS,\quad S=\sqrt{1-t^2}.
$$
Take $0<t\le1$, $h\ge0$, and keep both attractions and the
blockade unchanged. In the original C173 frame the forward hop
is $-b+ia$ or $b+ia$ up to conjugation and staggering.
The real-gauge convention here is a forward matrix element
$a+ib$ from $x$ to $x+1$. Thus the row evaluating the
wavefunction at $x+1$ uses $a-ib$.

There are **open** parameter regions with
$$
                   E_2=2E_1,\qquad E_3<3E_1 .                 \tag{31}
$$
Here unbound refers to the global energy bottom. A pair
localized at a different total momentum can still exist
at higher energy. The result proves that trimers preempt
the atom-pair crossing on the two paths below, a question
in [C182](../../codex/work_C182/PROOF.md). It does not identify
the winning species among all larger clusters.

For fixed $t$ let $h_2$ denote the smallest $h$ giving
$E_2=2E_1$. The inequalities in the middle column are strict.

| $t$ | Bracket on $h_2$ | (31) holds from $h_2$ through | Lower bound on $3E_1-E_3$ there |
|---|---|---:|---:|
| $1/4$ | $(0.00522937,0.00522938)$ | $0.00532$ | $0.00012$ |
| $3/5$ | $(0.06690308,0.06690309)$ | $0.075$ | $0.0059$ |

In particular the [coincidence on the symmetric line](WEAK.md)
fails after changing the hopping phase.

## An exact all-momentum test

Completing a square gives $E_1=-2-4t^2-2h$ and
$$
    e(k)-E_1=4(\cos k+t)^2+2h(1+t\cos k+S\sin k).
$$
The second term is nonnegative and both vanish at
$e^{ik}=-t-iS$. Compression of the independent particle
operators to allowed configurations preserves positivity.
Hence **each** $E_N-N E_1$ is nondecreasing in $h$ at fixed
$t$ and never positive by separated packets. This path
keeps the lower atomic valley stationary.

Write $T=-2E_1$. For $0\le s\le1$ use $q=\sqrt{1-s^2}$ and
$B=2-4s^2$. At pair momentum $2\theta$, $s=|\sin\theta|$,
the gap matrix after removing the centre phase has first and
second hops $2(a\cos\theta+b\sin\theta)$ and $B$.
The largest possible absolute first hop for this $s$ is
$A=2(aq+bs)$ and is attained. Let $D>2$ be the unique root
$$
       D+B^2/D+F=T,\qquad F=(D-2)(3D-2)/2 ,
       \qquad Q=(D+B)^2/D .
$$
The left side is strictly increasing on $D\ge2$ and starts
at most at $4<T$. Then $E_2=2E_1$ **if and only if**
$$
   \sqrt{(8+2h)(t-q)^2+2h(S-s)^2}+\sqrt F-\sqrt Q\ge0
                        \quad(0\le s\le1).                      \tag{32}
$$

For the proof change the sign of alternate gap entries
as needed. By [the half-line square completion](README.md)
a first hop $A$ is safe at threshold $-T$ if for some
$D'\ge2$ and $p'=D'+B^2/D'$,
$$
       A^2/(p'+2B)\le (D'-2)(3D'-2)/2,\qquad
       p'+A^2/(p'+2B)\le T .
$$
Our choices below have $p'+2B>0$.
If $Q\le F$, take $p'=T/2-B\ge D+B^2/D$,
so $D'\ge D$. The identity
$$
    T/2+B-A=4(t-q)^2+h[(t-q)^2+(S-s)^2]
$$
gives both inequalities since $A\le T/2+B=(Q+F)/2\le F$.
In this case (32) always holds.

If $Q>F$, take $D'=D$ to see that $A\le\sqrt{FQ}$
suffices. At equality the boundary matrix has a null vector
and the interior recurrence for that vector has characteristic
polynomial $\sqrt D\,z^2+\sqrt F\,z+B/\sqrt D$.
Both roots are strictly inside the unit disk by $|B|<D$
and $\sqrt F<(D+B)/\sqrt D$. This follows also by continuity
from zero middle coefficient, since the first unit-circle
crossing can only be at $z=\pm1$. Thus the threshold is
attained by a square-summable vector. The expectation of
the shifted matrix on that vector is affine in the first
hop and positive at hop zero by the same square completion
with $D'=2$ and $T>4$. It is therefore negative for every
larger first hop. This proves necessity. Finally
$2(T/2+B-A)=Q+F-2A$ turns the test into (32).

## Verification

The [pair certificate](tilt.py) tests a negative value
at one sine at the lower endpoint of each bracket.
At the upper endpoint it covers $[0,1]$ by closed intervals
on which the left side of (32) is strictly positive.
The implicit root is enclosed by interval Newton steps
starting from $[2,6]$ (the left side of the root equation
at 6 exceeds $T$ in both tests). Each step intersects
with the midpoint minus its residual divided by an enclosure
of $3D-3-B^2/D^2$ over the current interval.
Strictness and compactness give stability under small changes
of the parameters. Monotonicity in $h$ and continuity of
the spectral bottom locate the crossing.

At the last $h$ of each row the [trimer certificate](tilt_waves.py)
sums 27 geometric waves with fixed integer complex coefficients
using the [ordered-gap formula](SEVEN.md). The forward one-site
factor has coefficient $a-ib$. The code checks the norm,
decay and energy by 140-bit ball arithmetic. Monotonicity
gives the claimed margin throughout the interval.
The essential spectrum in that fibre is bounded below by
$E_1+E_2$ by the same finite-range
[exterior localization argument](CLUSTERS.md#bound-states-in-the-momentum-fibres),
so this is a bound trimer.

Run `python3 tilt.py` and `python3 tilt_waves.py`
with [python-flint](requirements.txt), under a second.
[Output](tilt.txt). Codex GPT-6, 2026-12-19. No independent review.
