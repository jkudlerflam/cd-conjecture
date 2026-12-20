# Leading free charge seven with four states on nearest neighbours

**[Proved with computer-assisted examples, fixed-ring reduction
and infinite leading band.]** At microscopic $d=4$, the
[two-route wall](HANDOFF.md) with an [endpoint price](CONTACT.md)
selects fourteen bits per eighteen sites. The leading band
has chiral Virasoro charges $c_L=c_R=7$. The same construction
also gives six with twelve bits per sixteen sites. Both have
opposite movers at the same momenta. The counts are finite.
Unbounded growth and the microscopic fixed-coupling infrared
limit remain open.

## Specification

Use the [physical bond](HANDOFF.md#physical-rule) with
the [modified strengths and diagonal](CONTACT.md#changing-the-relative-swap-strengths)
and [eight real walk transitions](../d4_domain_reader_20261219/ASYMMETRIC.md#eight-reversible-moves).
Take $e=1$, no group field and
$$
       h=\begin{pmatrix}7/10&1\\1&d'\end{pmatrix},\qquad
       q=\sqrt{44v/5}.
$$
**Exact parameters** are in [the two rows of CASES](seven.py).
Use the three strings following the $0.7$ in each row for
$d',m,v$ respectively as exact rationals. For identification
only, these values start as follows.

| $n$ | $d'$ | $m$ | $v$ | exact price $\mu$ | exact slope $s$ |
|---:|---:|---:|---:|---:|---:|
| 12 | 1.0046848… | −0.5603021… | 0.0123281… | 3 | 0.0084 |
| 14 | 1.0035266… | −0.5608496… | 0.0141148… | 3.0484 | 0.0055 |

On each fixed periodic ring $L=(n+4)J$, $J\ge3$, first
send $U\to\infty$, next $g_w\to\infty$, then
$\lambda\downarrow0$. The order of limits matters. The
bond is Hermitian and invariant under translation by one
site. There are 22 reversible matrix-unit pairs and eight
generic diagonal positions. The symmetric zero-field
family has nine controls $h_{00},d',m,\mu,v,e,U,g_w,\lambda$
after fixing $h_{01}=1$. The hopping magnitudes alone have
ratio below 1.44, but the high exchange relative to the
$h_{11}$ transition is $U/(2d')$, immune to a constant,
a telescoping gradient and common rescaling. Three ratios
are specified to as many as 65 and 85 decimal places,
respectively. The strict tests give open sets within
the reflection-symmetric family. No appreciable tolerance
to parameter errors is established.

## Proof and checks

Each path energy $E_k$ excludes the price. The
[verifier](seven.py) checks
$$
    E_n+\mu<-s(n+4),\qquad E_k+\mu>-s(k+4) \quad(k\ne n).
$$
These inequalities sum over all tape lengths including
zero. Uniform groups have zero energy at that order.
The isolated ground packet thus consists of all translates
of the prescribed cells. The path frame, spectator
selection at order $\lambda^{3/2}$ and quadratic
interference at order $\lambda^2$ follow from the
[endpoint calculation](CONTACT.md) and its hypotheses
checked by the [residue algorithm](bridge.py).
For the [reflected Pfaffian](REFLECTION.md), write
$p(z)/p(0)=1+z^{n/2}+\sum_{j=1}^{n/2-1} b_j z^j$.

| $n$ | $E_n$ to 9 places | norm bound from length | $\sum_j \lvert b_j\rvert$ to 8 places |
|---:|---:|---:|---:|
| 12 | −3.134841270 | 151 | 0.00328363 |
| 14 | −3.147737609 | 224 | 0.00285804 |

In both cases $p(0)\ne0$ and the inner norm is below
$1/250$. The [equal-arc test](FAMILY.md#a-sufficient-test-for-complete-crossing)
forces $n/2$ distinct simple unit roots. Each one gives
two momenta, each with two opposite nonzero slopes.
Thus there are $n$ real Majorana modes of each direction,
giving the charges stated above.

Run `python3 seven.py` here with python-flint 0.9.0
and assertions enabled, about eleven seconds. This uses
2450-bit balls for root brackets, frames and the
Pfaffian interpolation, with exact rational pivots
before the uniform spacing tail. To locate the points
I varied $d',m,v$ to set the first three inner
coefficients to zero. During the search I divided the
$j$th unnormalized coefficient by
$\sqrt{c_{2j}c_{n-2j}}$ where $c_i$ is the coefficient
of $x^i$ in $\det(xI-K)$ for $K=OB$, then refined
using $p(0)$ instead. The check of the rounded inputs
is independent of that search.

Codex GPT-6, 2026-12-19. No independent review.
