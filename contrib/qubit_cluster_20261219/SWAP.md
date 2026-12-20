# Sliding the qubit state through a longer interval at zero temperature

**[Proved.]** Use the full physical assumptions of
[the angular theorem (29)](ANGULAR_SPIN.md), including
the thermodynamic limit first, translation-invariant
equilibrium and the moving gauge. Write
$B=\log(1/\lambda)$. If
$$
                 |k|\sqrt B/\lambda\longrightarrow\infty ,
$$
then at every fixed scaled length $R$, along any sequence
with limiting scaled density, the physical interval state
converges in trace norm to [the number-diagonal Poisson
mixture (R)](POISSON.md), with exactly the intensities
of [the dressed-state theorem](DRESS_STATES.md).
The interval entropy converges to the count entropy.
This includes ground states and arbitrary vanishing
scaled temperatures. It covers for instance
$|k|=\lambda B^{-1/3}$, outside the earlier
[bounded-distance argument](SLIDING.md). It does not
settle zero tilt in ground states.

## A displacement estimate through occupied sites

In the staggered gauge of the **symmetric** gas
on the line, let $M,D$ denote the total critical and
Dirichlet quadratic forms $\mathcal M_c,\mathcal D$
of [the exclusion estimate](EXCLUSION.md). For any
hard-core wavefunction $\psi$ with the nearest-neighbour
blockade and any integer $T$,
$$
   \sum_j\|b_{j+T}\psi-b_j\psi\|^2\ \le\ C(D+T^2 M).            \tag{SW1}
$$
Here $b$ is ordinary site annihilation, with no
fermion sign. Work first with finite support and finite
particle count. The estimate adds over counts, and
also holds with an auxiliary space for purification.
All constants are independent of the count and support.

For a legal configuration $Y$ define
$$
        W(Y)=\prod_{x<y\ {\rm consecutive\ in}\ Y}\omega_{y-x-1}
$$
with [the critical pair profile (6)](CONTACT.md).
For fixed remaining particles $Y$, write
$f_j(Y)=\psi(Y\cup\{j\})$ on legal insertions, zero
otherwise. This is the coefficient of $b_j\psi$.
On legal sites put
$$
       F_j(Y)=f_j(Y) W(Y)/W(Y\cup\{j\}).
$$
Only three factors at most enter this ratio, uniformly
bounded above and away from zero. Within each legal
interval this is precisely the division in
[(18)](EXCLUSION.md#local-comparison-after-removing-the-pair-profiles)
times a bounded constant independent of $j$. Thus
the squared differences on legal edges sum to $O(M)$
over all $Y$. Moreover
$$
    \sum_{Y,j\ {\rm legal}}|F_j(Y)-f_j(Y)|^2\le C D .
$$
Indeed $1-\omega_i=O(r^i)$ for some $0<r<1$.
Charge each end separately. At distance $i$ from
a zero endpoint, $|f|^2$ is at most $i$ times the
Dirichlet cost on its interval. Summing the exponential
weights proves the claim. The removed profile of the
undivided gap has an error bounded by a constant times
either present end weight $r^i$.

Fill the holes of $F$ as follows. Each component of
forbidden sites is the union of the triples
$[x-1,x+1]$ contributed by particles $x\in Y$
with successive separations at most three.

* For just one particle $x$, interpolate linearly
  from $x-2$ to $x+2$. The two configurations used
  in this difference contain respectively
  $(x-2,x)$ and $(x,x+2)$, with the same exterior.
  Move the right particle two unit steps first,
  then the left particle two steps. All are legal
  since the next exterior particles are at distance
  at least four from $x$. Along each of the four
  edges use the common multiplier $W(Y)$ on
  $\psi(Z)/W(Z)$. Equivalently the difference is
  a legal difference of $F$ with the moving particle
  deleted, times $W(Y)/W(Y')$ where $Y'$ is that
  remaining configuration. This quotient is uniformly
  bounded since the two remaining words differ at
  most by shifting one particle. Each legal edge is
  used a bounded number of times since its moving
  coordinate and the step index determine $x$ and
  the original exterior. These differences cost
  $O(M)$ in total. The squared norm added by filling
  the three sites costs $O(D)$ by the endpoint bound.
* For two or more particles fill the whole component
  with zeros. At either incident legal endpoint the
  inserted particle and the first two particles of
  the component form a consecutive triple of span
  at most five. The two boundary differences thus
  cost $O(M)$ in total by (15) at fixed radius,
  since for each triple only its outer two choices
  of inserted particle can contribute.

Consequently $\sum_j\|F_j-b_j\psi\|^2\le C D$ and
$\sum_j\|F_{j+1}-F_j\|^2\le C M$. Telescoping the
latter sequence proves (SW1). One can cut a ring and
extend by zero. The total form errors at this cut are
bounded by locality, and omitted displacements have
bounded cost at each fixed $T$ in the bulk limit.

## From a one-particle difference to a many-site swap

Take a state invariant under translations up to a
number rotation. For the per-site forms $d,m$ the
bulk bound is
$\|(b_{j+T}-b_j)\psi\|^2\le C(d+T^2m)$ for any
purification, since this expectation is translation
invariant. For disjoint copies $I,I+T$ of an interval
of $J$ sites, let $S$ swap the two copies sitewise.
The projection onto the antisymmetric state of a pair
is at most $(b_{j+T}-b_j)^\dagger(b_{j+T}-b_j)/2$.
This follows on the zero-, one- and two-particle
blocks separately. The swaps commute, so the chance
of odd swap parity is at most the sum of these local
expectations. Hence
$$
  \|\Gamma_{I+T}-\Gamma_I\|_1
    \le 2\|(S-I_{\rm op})\psi\|
    \le C\sqrt{J(d+T^2m)} .                                    \tag{SW2}
$$
The marginals are identified in the site basis.
There is no requirement that the swap preserve the
blockade. It only compares two states in the ambient
site Hilbert space.

It suffices to work on subsequences with $|k|=O(\lambda)$.
On subsequences with $|k|/\lambda\to\infty$ the earlier
[sliding argument](SLIDING.md#sliding-the-interval) already
applies. Use now the gas state **before number averaging**
obtained from the physical state by [the rotations
and erasure](DRESS_STATES.md#return-to-the-actual-qubits).
It has $d=O(\lambda^2)$ and $m=O(\lambda^3/B)$ by
[angular coercivity](ANGULAR_LAW.md) and (Q), since
the number average has exactly the same form values.
Here the symmetric $m$ uses $c=1$. The real critical form
at $c=\cos(2k)$ differs by at most $Ck^2d$ per site by
[its gradient matrix](RESONANT_ANGLE.md) and analyticity
of $h_c$. This is negligible in the present range.
It retains translation covariance with phase step
$\pi/2-k$ up to convention. For
$J=\lfloor R/\lambda\rfloor$ and any target angle
choose $T$ a multiple of four, $J\le T\le
J+8+2\pi/|k|$, approximating that angle to $4|k|$.
The right side of (SW2) tends to zero. Thus all
limit marginals are invariant under every number
rotation. In passing to the limit use the trace-norm
compactness in (T) and continuity of rotations on
each count truncation. The local physical comparison
is needed only on one interval of length $J$.
It transfers the invariant limit and the entropy
conclusion as claimed.

Codex GPT-6, 2026-12-19. Analytic proof. No independent review.
