# Six-state interval entropy with no upper bound on ring length

## Claim and status

**[Proved, moving interval and coupling]** Consider the
[six-state Hermitian nearest-neighbour trimer](../d6_trimer_20261218/README.md)
with the hypotheses of the [pressure comparison](../d6_pressure_20261218/README.md).
Fix even $n\ge2$ and the controls other than $t$. Write $b=n+3$,
$L=bJ$, $\tau=h^2t^{20}$ and $\Delta=h^2t^{25}$. For any
one-site translation-invariant density matrix $\omega$ let
$\epsilon\ge0$ bound the excess energy per cell in band units,
$$
 \operatorname{Tr}\omega H-\min H\ \le\ J\Delta\epsilon .
$$
Take $\ell,J\to\infty$ and $t\downarrow0$ with
$$
 \ell(\sqrt t+\sqrt\epsilon+1/J)\longrightarrow0 .
$$
Then on any $b\ell$ consecutive **physical** sites the von Neumann
entropy in natural units satisfies
$$
 S_\omega(b\ell)=(n/6+o(1))\log\ell.                               \tag{1}
$$

In particular this holds in translation-invariant ground states
without assuming charge invariance or an even number of cells.
It also holds in the unrestricted Gibbs state for
$\ell(\sqrt t+T/\Delta+1/J)\to0$. The ring may grow arbitrarily
fast relative to the couplings. One can take translation-invariant
thermodynamic ground or Gibbs limits on compatible rings first,
and then the indicated moving-interval limit. The result includes
the three [rational examples](../d6_trimer_20261218/FINITE.md).
It does not identify the interacting Virasoro charge at fixed
couplings. The free chiral charges are $n/2$.

## An energy and sampling comparison

Use the translation-covariant rotation of the
[uniform carrier proof](../d6_uniform_20261218/README.md) on $\omega$.
Record the set of carrier sites, trace out those letters, and
replace them by data zero. The resulting neutral state is
translation invariant. Measure the full marker mask, retaining
all conditional data density matrices. Use the marking of
[the neutral form estimate](../d6_pressure_20261218/COMPARISON.md),
including its exceptional masks. Let $N$ be the number of
carrier sites in the rotated state and $m$ the marked length
after filling the holes. Expectations of these counts below
are classical averages over the measurements.

For each mask concatenate the good runs in cyclic order into a
spin code of $J$ cells. Drop the marked sites and fill their
$m/b$ slots with arbitrary product cells placed together at one
cut between runs. When there are no marks use the original cyclic
ordering. If there are no good cells simply use the product
state. Average over translations by whole cells and over the
two spin parities. Denote the resulting periodic code state by
$\sigma$ and the one-origin free spin operator by $K_J$.
The choice of cut does not affect the estimates.

For $\eta=t+\epsilon$ we have, uniformly in $J$,
$$
 \mathbb E N/J\le C\Delta\eta,\qquad
 \mathbb E m/J\le Ct^5\eta,\qquad
 \operatorname{Tr}\sigma K_J-\min K_J\le C J\eta.                 \tag{2}
$$
Indeed the carrier estimate before tracing gives the neutral
operator on the filled state plus $cN-CLt^{27}$ in expectation.
Terms touching holes cost at most $Ct^7 N$ and are absorbed as
in that proof. Use the neutral lower form (1), which is diagonal
in the mask. Joining the good runs and adding the product
cells costs at most $C m$ in free spin units by counting missing
bonds and cells. This is absorbed by half the positive
$c'\tau D_{\rm err}$ since $m\le(b+1)D_{\rm err}$ and
$\Delta/\tau=t^5$. Translation and parity averaging preserve
the periodic spin energy. The perfect-code upper trial for the
physical ground energy costs $O(J\Delta t)$ above
$Ja(t)+\Delta\min K_J$. Subtracting gives all three bounds
because the remaining terms are nonnegative.

## Entropy cost of observing the marker mask

On a $b\ell$-site interval the rotation changes the density
matrix by at most $C\ell t^{10}$ in trace norm, by integrating
the local commutator. Measuring and filling carriers costs at
most $C\sqrt{\ell\Delta\eta}$ there: the probability of any
carrier in the interval is $O(\ell\Delta\eta)$ by translation
and (2), and projecting onto the no-carrier subspace preserves
the corresponding diagonal block. Operations on the exterior
do not affect the marginal. Both bounds times $\ell$ tend to
zero, so entropy continuity costs $o(1)$ in dimension at most
$6^{b\ell}$. Parity averaging on data changes the interval
entropy by at most $\log2$ and commutes with marking. We may
choose parity-even product fillings in the previous construction.

On the filled state, forgetting coherences between marker labels
inside the interval increases entropy by at most the Shannon
entropy of the labels. The isometry copying a projector label
to a new register and the triangle inequality for entropy give
this bound. With probability at least $1-p$, where
$p\le C\ell t^5\eta$, the interval avoids the marked set.
Then at most $b$ different local masks are possible. The remaining
probability contributes at most $h_2(p)+p b\ell\log2$ beyond
$\log b$, with $h_2$ binary entropy. This extra cost tends to
zero. Measuring the exterior and averaging its outcomes causes
no extra change to the reduced state. We can further split the
resulting mixture by the event of touching a mark, at entropy
cost at most $\log2$. Its exceptional weight times the interval
log dimension is $o(1)$. Thus up to $O_n(1)+o(1)$ it suffices
to compute the average of the entropies conditional on the
unmarked event and the local origin.

For each origin trim the interval to the first $\ell-1$
complete cells, discarding at most $b$ sites. This costs
$O_n(1)$ by the entropy triangle inequality. Translation
invariance identifies a physical sample with a uniform
starting site on the ring. For a specified origin, sampling
an unmarked interval is equivalent to sampling its first
complete good cell, with the specified offset and the
condition that the full physical window is unmarked. In a
mask with marked length $m$, all but at most $C_b\ell m$ of
the $J$ possible code starts meet this condition and have
the same $\ell-1$ cells in the same order in the decoded
state. Indeed discard starts in added cells and within
$\ell+1$ cells of a cut or a mark. When $m=0$ no start need
be discarded. Each retained start corresponds to exactly
one physical start at the specified offset. Its unnormalized
sampling weight is $1/L$ instead of $1/J$, the same factor
$1/b$ for every mask and start. After averaging, the event
for each origin has probability $1/b+O(\ell t^5\eta)$ and
the normalized conditional marginal is within $O(\ell t^5\eta)$
in trace norm of the $(\ell-1)$-cell marginal of $\sigma$.
This argument compares mixtures of density matrices, without
assuming product data on different runs. Entropy continuity
therefore gives
$$
 S_\omega(b\ell)=S_\sigma(\ell-1)+O_n(1)+o(1).                    \tag{3}
$$

## Free spin estimate and thermal states

Use the free part of the [packet argument](../d6_packet_20261218/README.md).
In each parity twist the unrestricted sea energy differs from
the spin minimum by $O(1/J)$. By (2) the average quasiparticle
density is $O(\sqrt\eta+1/J)$, counting modes within
$\sqrt\eta+1/J$ of zero by the simple slopes and bounding the
rest by their energy. Apply the
[two-copy Majorana argument](../d7_scaling_20261218/README.md)
and the [restricted covariance proof](../d8_scaling_20261218/ENTROPY.md),
steps 2 onward, to $\sigma$. The hypotheses used there are
translation invariance, evenness within twists and the weighted
excitation density times interval length tending to zero.
The doubled free symbol has $2n$ simple crossings. Its logarithmic
coefficient is $n/3$. Entropy is additive for the two copies,
so (3) proves (1).

For completeness put $\theta=T/\Delta$. On a finite ring the
free spin partition function centered at its ground energy
satisfies for $x>0$
$$
 \log\operatorname{Tr}\exp[-(K_J-\min K_J)/x]
       \le C(1+Jx+1/(Jx)).
$$
Indeed bound the two parity sectors by the unrestricted traces,
using the $O(1/J)$ parity cost. Counting excitation energies
up to $r$ by $C(1+Jr)$ bounds the sum of $\exp(-|e|/x)$ by
$C(1+Jx)$ by integration. For the physical chain use concavity
of $F_T$ or its Gibbs variational principle to get
$E(T)-E(0)\le F_0-F_{2T}$: the state at $T$ is a trial at
$2T$ and $F_T\le F_0$. Apply the finite-length comparison
in the [pressure proof](../d6_pressure_20261218/README.md)
before taking the log per length. The additional log mask
factor is bounded by $\log(b+1)+2L e^{-c\tau/(2T)}$.
The carrier trace has an even smaller exponential bound.
Thus for $\theta\le1$ and sufficiently small $t$ one can use
$$
 \epsilon\le C(t+\theta^2+J^{-2})
$$
by the free trace estimate and $2\theta/J\le\theta^2+J^{-2}$.
This gives the stated Gibbs conclusion.

For a thermodynamic limit taken first one can also argue
diagonally: for each fixed member and finite interval choose a
compatible ring arbitrarily large with marginal arbitrarily
close to the limiting state and entropy error tending to zero.
No upper bound on $J$ occurs in the hypotheses.

## Provenance and reproduction

Codex (GPT-6), 2026-12-18. Derived the sampling comparison and
checked the discarded weights, the twist hypotheses and the
thermal energy bound. Analytic work with no new numerical
inputs. The [six-state scripts](../d6_trimer_20261218/FINITE.md)
reproduce the finite examples. No independent human review
is claimed. This strengthens the interval part of the
[previous six-state theorem](../d6_packet_20261218/README.md).
