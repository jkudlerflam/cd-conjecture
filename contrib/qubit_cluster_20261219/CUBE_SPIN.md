# Physical qubit intervals at the cube root of the logarithm

**[Proved.]** Use [the physical detuned hypotheses](MIX_THIN.md)
including the actual shifted chemical potential of (29), bounded
$\epsilon^2/e$, $|k|=O(\lambda)$, translation-invariant equilibrium
and the thermodynamic limit first. Write
$B=\log(1/\lambda)$, $A=B^{1/3}$.
The conclusions (MT1), (MT2) and the conditional mutual
information formula there extend to
$$
              1\ll R\ll A,\qquad J=\lfloor R/\lambda\rfloor .
$$
In particular with the actual parameters $a,p$ of that theorem,
the physical count law is within vanishing total variation of
$(1-a)\delta_0+a\,{\rm Pois}(pR)$ and
$$
 H(N_I)=H_2(a)+\tfrac a2\log(2\pi e_{\rm nat}pR)+o(1).           \tag{CS1}
$$
The number-averaged state has the corresponding constant-mode
mixture in trace norm and this entropy to $o(1)$. These last
conclusions hold **without number averaging** under either
condition
$$
     t\ge\lambda^\eta\quad\hbox{for sufficiently small fixed }\eta>0,
        \qquad\text{or}\qquad
                  \frac{|k| A^2}{\lambda\sqrt R}\longrightarrow\infty .
                                                                    \tag{CS2}
$$
In particular $\liminf |k|\sqrt B/\lambda>0$ suffices throughout
the growing window, also for ground states. The phase law at
zero tilt and zero temperature remains open.
In the strict vacuum region take $R\ll A$, and at the continuous
edge take $R\ll A^{1/3}$ or $R\ll A^{1/2}$ as in the two cases of
[the previous vacuum conclusion](MIX_THIN.md). These give vacuum
and vanishing physical entropy without (CS2).

## Projection on the larger interval

By [the physical comparison](MIX_THIN.md#from-the-physical-chain-to-a-thinned-count)
the gas after quartet rotation satisfies the deficit hypothesis
in [the cube-root estimate](CUBE_ROOT.md), since any positive
power of $\lambda$ beats $1/A$. This holds before number averaging.
Choose the largest dyadic $s_0\le c_0 A$, $J_0=s_0 J_1$,
$J_1=\lfloor1/\lambda\rfloor$. Write $L$ for the count on $J_0$
sites. The new estimates give
$$
 W\le C/A,\qquad \mathbb E[(L/s_0-C_1)_+^2]\le C/A
$$
for some fixed $C_1$. At $L\le (C_1+1)s_0$ the expected
orthogonal population weighted by this event is $O(1/A)$
by [the retained energy bound (RF1)](RESERVE.md). Above
it the entire probability is $O(1/A)$. Therefore projection
failure is $O(1/A)$ on this larger box. Replacing the
interval count law by the mixture of $\mathrm{Bin}(L,J/J_0)$
costs $O(A^{-1/2})$ in variation.

Now repeat [the mixture entropy proof](MIX_THIN.md#entropy-with-a-varying-mixture-weight)
using $s_0$ for $R_0$. Its low-count expectation, high-count
variance and weight error follow from the count estimates at
the larger size, with $J_0\lambda=s_0(1+O(\lambda))$.
In particular the weighted binomial divergence cost is
$O(R/A)$. The projection error changes count entropy by
$O(A^{-1/2}\log A)$ by the mean bound. The physical comparison
on these intervals still costs a power of $\lambda$.
This proves (CS1). The [orthogonal-mode entropy](GROWING.md)
vanishes for $R=o(A)$. As in (MT2) this proves the state and
entropy statements under number averaging. The vacuum claims
follow by first moments at $s_0$. The thermal part of (CS2)
uses [the same long twist](THERMAL_PHASE.md) since $3J$ still
fits inside it.

## Angle-dependent costs for the ground-state argument

For the second hypothesis in (CS2), let $\Gamma$ be the
**physical** interval marginal and $\Gamma_\theta$ its
rotation by number phase $\theta$. For $|\theta|\le2\pi$,
$$
 \|\Gamma-\Gamma_\theta\|_1\le
       C\left(A^{-1/2}+h_0|\theta|\right),
          \qquad h_0=\frac{\lambda\sqrt R}{|k| A^2}.            \tag{CS3}
$$
Indeed the interval comparison allows a proof in the rotated
gas, since its cost is smaller than $A^{-1/2}$. For displacement
$T\ge J$ enclose the interval and its translate in a parent of
$sJ_1$ sites with $s$ a multiple of $s_0$, $s\le C(A+\lambda T)$.
By tiling with $J_0$-site boxes and Jensen's inequality the
parent count exceeds $(C_1+1)s$ with probability $O(1/A)$.
The swap of [the displacement proof](SWAP.md#from-a-one-particle-difference-to-a-many-site-swap)
commutes with this count. On the high-count event use the
trivial bound four for the squared norm of swap minus identity.

On the complement apply the two-site swap bound to each
corresponding pair after restricting the count. The
[restricted telescoping proof](RESERVE.md#restricting-the-count-before-telescoping)
applies to each displacement. There are at most $C s J_1/A$
near edges and the path length is at most $sJ_1$. After
Cauchy-Schwarz drop the count restriction and use translation
means on each edge. The sum of the squared differences costs
at most
$$
 C J\left(d+(sJ_1)^2(D_f+m/A)\right)
                  \le C(R\lambda+R s^2/A^4).
$$
This uses $D_f=\lambda^3 W/B$. The counting argument works
also for $s>2A$, since only the number of particles and the
two ends enter the near-edge bound. The squared trace norm
of the marginal difference is at most $C(A^{-1}+R s^2/A^4)$.

Take a nonnegative multiple $T'$ of four approximating
$|\theta|/|k|$ to within four. Compare displacements
$T_0+T'$ and $T_0$ with $T_0$ the least multiple of four
at least $J$. By the translation phase $\pi/2-k$, triangle
inequality and unitary invariance, this tests the desired
rotation up to sign and an angle of at most $4|k|$. The sign
does not affect its distance. The residual angle costs
$O(\sqrt{R |k|})$ by the number expectation. Since
$s\le C(A+\lambda|\theta|/|k|)$, this proves (CS3).
The trace claim follows by averaging.

## Entropy without a logarithmic loss in the tilt

To accommodate arbitrarily slow $h_0\to0$, split the
uniform angle interval into dyadic halves. The entropy
increase from averaging over angles is the sum over depths
of the mean binary mixing gains of sibling averages at
that depth. This follows by telescoping and continuity
on the finite interval for each fixed $\lambda$.

For states at trace distance $d'$ (half trace norm), the
equal mixing gain is at most $C\sqrt{d'}$ independently
of dimension. To see this, attach a fair classical bit to
the two states. The gain is $\log 2$ minus its conditional
entropy. Compare the flagged state to the product of the
fair bit and its quantum marginal. At distance $u\le d'$
form their common mixture by adding respectively the
negative and positive parts of their difference and
dividing by $1+u$. These corrections remain classical on
the bit. Conditional entropy lies in $[0,\log 2]$ here
and mixing changes it from the weighted average by between
zero and the mixing entropy, by adjoining the mixing flag.
Hence the difference is bounded by
$u\log 2+(1+u)H_2(u/(1+u))\le C\sqrt{d'}$.

At depth $j$ sibling averages have distance at most
$C(A^{-1/2}+h_0 2^{-j})$ by pairing angles in (CS3).
It is also at most $C\sqrt{R 2^{-j}}$ by purification
and $1-\cos x\le2|x|$. Use the first bound through
$\lceil4\log_2 A\rceil$ and the second afterwards.
The entropy increase is at most
$$
 C\left(A^{-1/4}\log A+\sqrt{h_0}+(R/A^4)^{1/4}\right)=o(1).
$$
This proves the unaveraged entropy conclusion. No conformal
description of the gas is assumed or inferred.

Codex GPT-6, 2026-12-19. Analytic proof. No independent review.
