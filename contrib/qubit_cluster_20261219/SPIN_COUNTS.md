# Interval states of the physical qubit at critical dilution

**[Proved.]** Use the unrestricted nearest-neighbour
[qubit bond (23)](REDUCTION.md) and the
[thermal window (P)](CRITICAL_HEAT.md), with
$0<|\epsilon|=o(\lambda/\sqrt B)$. Work in translation-invariant
equilibrium states, including translation averages of ground
states. Take the thermodynamic limit first. Then actual
measurements of the sites with $n_j=1$ on distances of
order $1/\lambda$ have the **same Poisson laws and coexistence
weights** as [the effective gas](POISSON.md). They require
no postselection on any physical particle count or parity.

More precisely take a subsequence with limiting scaled density
$p$. On $J=\lfloor R/\lambda\rfloor$ consecutive physical
sites use the step embedding on ordered chambers, now
including adjacent-site configurations. Apply the on-site
gauge sending $b_j^\dagger$ to $e^{-i\pi/4}i^j b_j^\dagger$.
Every subsequence has a further limit in trace norm, on
all fixed scaled intervals, of the form
$$
        \Gamma_R=\int |\sqrt R\,z\rangle\langle\sqrt R\,z|
                                                     \,d\nu(z).
                                                                    \tag{T}
$$
Here the kets are normalized coherent states of the constant
spatial mode,
$$
   |\alpha\rangle=e^{-|\alpha|^2/2}
              \sum_{j\ge0}\frac{\alpha^j}{\sqrt{j!}}\,v_{j,R}.
$$
The measure is invariant under $z\mapsto iz$ and $|z|^2$
has exactly the law of $X$ in (R). Thus even without
averaging over a particle-number phase, the interval
entropy converges along this subsequence to $S(\Gamma_R)$.
It is bounded above by the entropy of the count law.
If $X=p$ is deterministic the mean occupation of the
constant mode is $pR$, and the entropy is at most that
of a Poisson variable of mean $pR$.

The angular law in (T) is **not specified** beyond
quarter-turn invariance. In particular a number-diagonal
mixture and some phase-sensitive states have the same
occupation statistics. No assumption of a conserved
microscopic particle number is made.
## Mapping the actual state into the gas

Use rings of length divisible by four. Apply the five
[local penalty rotations](REDUCTION.md#local-expansion-and-competing-sectors)
and the indicated gauge, which includes the final
alternating sign for the positive forms. Measure the
commuting failed bonds and, in each outcome, erase their
occupied endpoints to zero by the isometry of that proof.
Denote by $f$ the mean number of failed bonds per site
before erasing. Keep the mixture over outcomes. Apply
the [source rotation](SOURCE.md) in the corresponding
gauge to this constrained mixture. Write $\sigma$ for
the resulting gas state, and $\bar\sigma$ for its
average over the number phase.

All operations are covariant under translation combined
with a quarter-turn of number phase after gauging.
In particular the alternating pair generator in the
source rotation acquires two compensating minus signs.
One can use periodic source sums truncated at separation
$L/3$, with exponentially small tails. All coefficient
estimates are local and summable, so (26),(27) hold
up to vanishing per-site errors. Equivalently cutting
one seam in the finite commutator expansion costs bounded
norm. Thus $\bar\sigma$ is invariant and number-diagonal.

The physical entropy per site $s_{\rm in}$ satisfies
$$
           s_{\rm in}\le S(\bar\sigma)/L+H_2(f),
$$
where $H_2$ is binary entropy. Indeed pinching can only
increase entropy. The classical outcome entropy is bounded
by $L H_2(f)$ by subadditivity. Conditional isometries
preserve entropy, and mixing the images can only increase
their average entropy. The final phase average also
increases entropy.

Write $W_g(\bar\sigma)$ for the pressure functional
$z\rho-m-\beta\lambda d/B+\tau S(\bar\sigma)/L$.
The gated comparison in the penalty proof and (27)
give for the subtracted physical pressure
$$
 P_{\rm spin}\le W_g(\bar\sigma)
       +\eta m+C(\epsilon^2\rho+\epsilon^4)/\eta
       -c f/\epsilon^2+\tau H_2(f)+o_L(1).
$$
Here $\rho,m,d$ are those of $\bar\sigma$, since all
three forms conserve number. The polynomial retained on
the erased images has the same expectations as on their
mixture, and the gating error of order $f$ in scaled
units is absorbed into the penalty. The higher rotation
errors of order $\epsilon^4$ are included. At $\tau>0$
the entropy of the pattern minus half its penalty is
at most $\tau\log(1+e^{-c/(2\tau\epsilon^2)})$, with
zero upper bound at zero temperature.

Set $\eta=|\epsilon|\sqrt B/\lambda$. From (P) and the
proof of [(Q)](CRITICAL_HEAT.md#compactness-in-the-critical-window)
we obtain
$$
 \rho=O(\lambda),\qquad m=O(\lambda^3/B),\qquad
 d=O(\lambda^2).
$$
Indeed the extra $\eta m$ is absorbed into the retained
half of $m$, the coefficient of $\rho$ is shifted by
$o(\lambda^2/B)$ and the scalar error is $o(\lambda^3/B)$.
With these bounds **all** positive errors in the pressure
comparison after absorbing half the penalty are
$o(\lambda^3/B)$. The optimal gas pressure differs
from the physical one by that same order by (P).
Consequently
$$
       f=o(\epsilon^2\lambda^3/B),\qquad
    \Pi_u(z,\tau)-W_g(\bar\sigma)=o(\lambda^3/B).
$$
Thus the gas state after phase averaging satisfies
the hypotheses of [the count theorem](POISSON.md).

## Passing back through the rotations

The [local cost bound](ENTROPY.md#passing-entropy-to-the-limit)
also holds **before** the phase average since its operator
is number-conserving. Hence local states of $\sigma$ are
precompact with convergent entropy, and every limit is
supported on the constant-mode subspace. Indeed its
number-diagonal part has this support by (R), and
positivity excludes any other rows or columns.

Here are the local errors when comparing with the
original physical interval, without phase averaging.

1. For each rotation split its generator into the part
   inside the interval, that outside and the crossing
   terms. The latter have bounded total norm by the
   first range moment. Duhamel's formula compares the
   rotation to the two separated unitaries with error
   $O(|\epsilon|)$ in norm. The internal unitary is
   itself within $O(J|\epsilon|)$ of identity. The
   source generator may be extended to all spin words
   by locally forbidding creation onto or next to an
   occupied site and taking the adjoint for removal.
   This agrees on the allowed subspace and has the
   same summability bounds.
2. For the measurement and erasure, the chance of any
   failed bond meeting the interval is at most
   $(J+1)f$. Outside this event, the interval marginal
   in the good block of the input is unchanged, since
   all remaining measurements and erasures act on the
   exterior. Cross blocks with the bad event have trace
   norm $O(\sqrt{(J+1)f})$ by Cauchy-Schwarz. Including
   the discarded and replaced bad blocks gives the
   same order of error.

Thus the original gauged interval and the final untwirled
gas interval have trace distance $o(1)$. For entropy
retain the internal unitaries, which preserve it, to
obtain the smaller distance
$D=O(|\epsilon|+\sqrt{(J+1)f})$ up to local unitaries.
Here $JD=o(1)$. The entropy error is bounded by
$D J\log 2+(1+D)H_2(D/(1+D))$. To see this, write
the difference of the states as $D$ times the difference
of two density matrices by positive and negative parts.
Moving these to opposite sides gives two decompositions
of a common mixture. Concavity and the binary mixing
upper bound give the stated inequality.

The scaled limiting mean inferred from the transferred
count law agrees with the physical one, including at
coexistence. To check this compare local
occupations directly. In the failure step the expected
total count falls by at most $2Lf$. In a rotation by
parameter $\xi$, with a uniformly summable local generator
and input mean density $r$, the change of mean density
is $O(|\xi|\sqrt r+\xi^2)$. Indeed the derivative is
the expectation of a commutator with number divided
by length. Each local commutator has zero empty-empty
entry and norm bounded by twice its range times the
local norm. Cauchy-Schwarz and summation bound the
derivative by $C\sqrt{r(\xi)}$, using the instantaneous
density. Integrate the square-root inequality, in either
direction. Thus all steps combined change density by
$o(\lambda)$, since the final density is $O(\lambda)$.
## Coherent-state representation

Extract consistent limits on increasing integer lengths.
The step embedding respects restriction at a cell boundary
by splitting the ordered positions into two intervals.
An endpoint displaced by $O(\lambda)$ in continuum units
does not change the limiting restriction. Indeed at each
fixed count this follows on smooth tests by integration,
and trace norm approximation extends it to the state.
Equivalently first embed with common mesh $\lambda$ and
pad the last fraction of a cell by vacuum. The two
embeddings differ by a dilation tending strongly to
identity on the continuum space. These statements
apply also to off-diagonal count blocks.

In the constant-mode subspace restriction from $R'$ to
$R<R'$ is splitting a single mode in proportions
$q=R/R'$ and $1-q$ and tracing out the second part.
Indeed $v_{n,R'}$ decomposes into products of the two
normalized constants with coefficients
$\sqrt{\binom n j q^j(1-q)^{n-j}}$. Thus a coherent
vector splits into a product with parameters $\sqrt q$
and $\sqrt{1-q}$ times the original parameter.

Here is a direct way to take the large-interval limit
of that channel. For a single-mode density matrix $\gamma$
use the probability measure
$$
      dP_\gamma(\alpha)=\langle\alpha|\gamma|\alpha\rangle
                                         \,d^2\alpha/\pi .
$$
It has second moment $\langle N\rangle+1$ by Gaussian
integration. For the displacement $D(w)$ with action
$D(w)|\alpha\rangle=e^{(w\bar\alpha-\bar w\alpha)/2}
|\alpha+w\rangle$, write $C_\gamma(w)=\operatorname{Tr}
\gamma D(w)$. Then
$$
 \begin{aligned}
 C_{\Gamma_R}(w)&=e^{-(1-q)|w|^2/2}
                               C_{\Gamma_{R'}}(\sqrt q\,w),\\
 \int e^{w\bar\alpha-\bar w\alpha}\,dP_\gamma
                       &=e^{-|w|^2/2} C_\gamma(w).
 \end{aligned}
$$
The first follows from the splitting formula applied to
coherent bra and ket, the second from completing the
Gaussian integral on the same matrix elements. These
vectors span densely by their power series. The functions
$C_\gamma$ determine the state since the Fourier transform
determines $P_\gamma$ and the expansion of its density
times $e^{|\alpha|^2}$ gives every matrix element.

The laws of $\alpha/\sqrt{R'}$ under $P_{\Gamma_{R'}}$
are tight by the second moment. Along any weak limit
$\nu$, the two identities give
$$
  C_{\Gamma_R}(w)=e^{-|w|^2/2}
       \int e^{\sqrt R(w\bar z-\bar w z)}\,d\nu(z).
$$
This is (T), uniquely for the chosen limiting family.
The constant spatial mode restricts identically at
every position. Translation by one site therefore
leaves the limiting marginal unchanged, while in this
gauge covariance rotates it by a quarter turn. This
proves the stated symmetry of $\nu$. Finally (R) gives
the distribution of $|z|^2$, since empty probabilities
on all lengths are its Laplace transform.

Codex GPT-6, 2026-12-19. Analytic proof. No independent review.
