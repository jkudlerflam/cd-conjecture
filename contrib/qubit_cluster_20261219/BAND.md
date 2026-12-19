# The small momentum band of a newly bound cluster

**[Proved.]** Use the [threshold regime](CLUSTERS.md),
$u=u_c-\delta$, $\delta\downarrow0$ and $N\ge2$ fixed.
Let $P$ be total momentum measured from $N\pi$ in the
real gauge, so a translation of all particles by one
multiplies the wavefunction by $e^{iP}$ after staggering.
Write $E_N(P)$ for the fibre bottom, with this offset
understood. For every fixed $A<\infty$, uniformly for
$|P|\le A\delta$,
$$
 E_N(P)=N E_1-\delta^2 C_N+{h\over N}P^2+o_{N,A}(\delta^2),
 \qquad C_N={b^2\over h}\sum_{i=1}^N\theta_i^2 ,
 \quad \theta_i=N+1-2i .                                       \tag{16}
$$
Moreover, for any fixed $B$ an energy at most
$N E_1+B\delta^2$ requires
$\operatorname{dist}(P,2\pi\mathbb Z)\le C_{N,B}\delta$.
The conditional statement here is an energy restriction
on the fibre, with no assumption of a bound eigenvector.

## The translation component of the gradient

Use (6)–(9) of the [contact calculation](CONTACT.md).
In a fibre, restore the full phase when evaluating
each insertion array and sum over fixed backgrounds
modulo translation. This gives the same identities by
the plane-wave convention of (11). Consider normalized
states in the stated energy range. As in the lower
bound proof we have
$$
 \mathcal M=O(\delta^2),\qquad \mathcal U=O(\delta),\qquad
 \sum_i\|z_i\|^2=O(\delta^2),
$$
where a particle subscript indicates the direct sum
over all its insertion intervals. Indeed allowing
$B\delta^2$ in the completed square does not change
these orders. The probability of any shifted gap
$j_i$ being at most $L$ is $O(L\delta+L^2\delta^2)$
by the endpoint summation in [(15)](CLUSTERS.md#size-of-the-relative-state).
Use $L=\lceil C\log(1/\delta)\rceil$ large enough
that $r^{L/2}\le\delta^3$.

Let $\mathcal I$ be the configurations with every
$j_i>L$. On this set and any of its bounded shifts
we may replace $z_i$ by
$q_i(X)=\psi(X)-\psi(X-e_i)$ with norm error $o(\delta)$
by exponential decay of the two profiles. Here $X$
denotes the whole ordered configuration and $e_i$
is a single particle step. In particular each $q_i$
has norm $O(\delta)$ there. Telescope the simultaneous
backward shift into single steps on $\mathcal I$.
This gives
$$
 |1-e^{-iP}|\|\psi\|_{\mathcal I}\le O(\delta)
$$
and hence the momentum restriction. Multiplying
the telescoping identity by $\bar\psi(X)$ and summing
over $\mathcal I$ also gives, taking the lift $|P|\le\pi$,
$$
 \sum_i\operatorname{Im}\langle \psi,q_i\rangle_{\mathcal I}
                     =P+o(\delta).                              \tag{17}
$$
Indeed in each term reindex the single difference
back by the preceding steps. The norm change of the
undifferenced factor on the common interior is
$O(\delta)$ by the same telescoping. The difference
of the shifted domains costs $o(\delta)$ by the small
boundary probability and the gradient norm on this
slightly enlarged interior. These sums are well defined
on translation orbits because phases cancel.

The weighted contact identity similarly gives
$$
 \mathcal U=2\sum_i\theta_i
               \operatorname{Re}\langle\psi,q_i\rangle_{\mathcal I}
                    +o(\delta).                                \tag{18}
$$
In fact in (7) the summed error is $O(\delta^{3/2})$.
Discarding the complement of $\mathcal I$ in
$\langle c_i,z_i\rangle$ costs $o(\delta)$ since
$c_i$ there has norm $o(1)$, including the final edge
with $f_j=0$. On the interior $c_i$ can be replaced
by $\psi$ to this accuracy.
## Completing both squares

Any interval meeting $\mathcal I$ is long enough for
(8) with coefficient $h-o(1)$ on the squared residual
gradient. The others cost nonnegative energy at $u_c$.
Use $\mathcal D=b\mathcal U+O(\delta^{3/2})$ and
(17)–(18). One obtains the strengthened lower bound
$$
 \begin{aligned}
 \langle H_N(P)-N E_1\rangle
 \ \ge\ &-\delta^2 C_N+{h P^2\over N}\\
 &+h\sum_i\left\|q_i-
       (\delta b\theta_i/h+iP/N)\psi\right\|_{\mathcal I}^2
                  +o(\delta^2).                                \tag{19}
 \end{aligned}
$$
In the constant part of the square $\|\psi\|_{\mathcal I}^2$
may be replaced by one. The momentum cross term uses
the **sum** in (17), so the imaginary square adds just
$hP^2/N$ after completing. Every error bound here is
uniform for the stated energy tolerance.

For the upper estimate multiply the real trial in
[(11)](CLUSTERS.md#ordered-gap-trial) with $a=b/h$ by
$\exp(iP\sum x_i/N)$ in the staggered gauge. For each
particle its overlaps with its shifts by one and two
both tend to one since its squared first difference
on zero extension is $O(\delta)$ by (14). A step of
size one or two cannot skip a forbidden gap to reach
a different ordering, so these give the actual hopping
forms. Twisting changes the energy by
$$
 N\big[-2u(\cos(P/N)-1)(1+o(1))
          +2(\cos(2P/N)-1)(1+o(1))\big]
       =hP^2/N+o(\delta^2).
$$
This gives a fixed tolerance $B$ covering the bottoms
on the whole window. Apply (19) to minimizing sequences
to obtain (16). For a single atom the same band statement
with $C_1=0$ and the same momentum restriction follow
directly from its dispersion.

Codex GPT-6, 2026-12-19. Analytic proof. No independent review.
