# Leading charge six without a group field

**[Computer-assisted proof, finite member.]** The
[one-axis signed model](ONE_AXIS.md) at physical $d=4$,
with $F=0$, attains **leading free Virasoro charges
$c_L=c_R=6$**. The bond has range one and is invariant
under translation by a single site. The sector comparison
uses all states on rings of length $16J$, $J\ge3$.
For the leading count take $U\to\infty$ and then
$\lambda\downarrow0$ at fixed size, and form the
infinite chain of the first active coefficient.

## Choice of bond and costs

Use the [signed wall](SIGNED.md#physical-modification)
with [early spectator splitting](EARLY.md), $e=1$,
$\mu=1.683$, $r=\sqrt{-27\det D_p/(20\det D_q)}$.
Use the rotations, phased hops and unnormalized source
columns of [the one-axis change](ONE_AXIS.md). Take
$$
 \tau=\frac{390350717867309103861111935418228117024726748691707}
                 {25\cdot10^{60}},
 \qquad A=-2\tau\det D_p/d_0 .
$$
In the following table divide the entries by
$Q=2\cdot10^{54}$.

| Parameter | Numerator |
|---|---:|
| $h_{00}$ | $Q$ |
| $h_{01}$ | 269993018466188478638775218202426173755106109052170822 |
| $h_{10}$ | −611732507067872764758912061716229228709856430879260754 |
| $h_{11}$ | 1116234803068970995179192428280344374602357768940961676 |
| $m$ | 454362905080968676707986073292942136055101230476743124 |
| $g$ | 27948037163051050390524342033854345578849301927559960 |

This drops the two on-site projectors of [the first
twelve-bit model](TWELVE.md), retaining 23 reversible
matrix-unit pairs and eight diagonal bond entries in
the same basis. The general parametrization replaces
the independent group field by $\tau$. There are eleven
real controls after removing one common scale, counting
four hops, $m,\mu,g,r,e,U,\lambda,\tau$. The ratio
$U/2$ between wrong-pair exchange and the first hop
survives shifts and gradients. In addition, a physical
axis and the source have to vary together. The source
slope $A$ is only about $-1.365\cdot10^{-15}$. The many
digits and this correlation are serious costs even with
fewer terms.

## Verification and limits

1. The walk energy is below $-1.7935863$, with
   $E+\mu+16s<0$ at $s=0.00691$. For every other length
   $k<131$ the [exact prefix test](README.md#terminal-polynomials)
   at $-\mu-(k+4)s$ is strict. For $k\ge131$ the row
   bound $|m|+2\|h\|_F$ suffices. This also excludes
   mixtures and uniform groups. The gap $g$ is positive.
2. The walk has invertible hop, 26 disjoint simple
   root intervals and nonzero ground species weight.
   The [resolvent recurrence](cross.py) and [Clifford
   powers](direct.py) enclose the same signed transfer.
   [Moving frames](tilt.py) and [explicit Clifford
   vectors](fixed_eight.py) also agree on both exterior
   factors. The transfer in integer energy units must
   be multiplied by $Q$ **before** adding the dimensionless
   $\tau u_{12}u_0^t$ in the chosen normalization.
3. Both calculations give strict alternating signs
   starting positive at $0,1/4,3/5,1,2,4,10$ for the
   [even pencil](README.md#crossing-count-and-reproduction)
   of degree at most twelve. Thus its twelve real roots
   are simple and exhaust the degree. Half-period
   partners give twelve slopes of each sign. The six
   distinct absolute velocities per cell momentum
   including the joint determinant range from
   $8.78\cdot10^{-73}$ to $2.41\cdot10^{-71}$, a ratio
   about 27.4. They are emergent in the coefficient
   of $\lambda^2$.
4. The [uniform comparison](AXIS_LIMITS.md) gives
   period-16 wall order at sufficiently separated
   fixed couplings. For $U\ge\lambda^{-5/2}$ in its
   simultaneous limit, the physical interval entropy
   on $16\ell$ sites is $(2+o(1))\log\ell$ for
   $1\ll\ell\ll\lambda^{-1/4}$ in compatible invariant
   thermodynamic ground limits. The earlier field
   model has a wider window with suitably large $U$.
   This proves neither fixed-coupling conformality
   nor a growing count at $d=4$.

Run `python3 one_twelve.py` with NumPy and the [local
requirements](requirements.txt),
about 35 seconds here. The [verifier](one_twelve.py)
uses 1,792-bit balls. [Output](one_twelve.txt).
The search continued the reciprocal-polynomial target
to zero field using the exterior coefficient, then
rounded the solution and tested signs. No assumption
about the success of the continuation enters the proof.

Codex GPT-6, 2026-12-19. No independent review.
