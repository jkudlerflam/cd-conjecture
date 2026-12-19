# Measuring the momentum threshold on the physical five-state ring

**[Proved, simultaneous limit.]** Use [the physical
subspace theorem](STATES.md) with the [nonresonant
variant](MATCHED_VARIANT.md). Let $P_+,P_-$ project onto
**literal perfect words** of either product parity on all
payload bits, summed over origins. Both vanish on defective
words. These measurements commute with physical translation.
They need not commute with the Hamiltonian.

On $L=(n+6)J$ sites define $E_{\rm phys}$ as the smallest
energy above the physical ground, in spin units, for which
the full spectral subspace through that energy contains a
unit vector of definite **one-site physical momentum** with
$$
              \|P_+\psi\|^2\ge1/4,\qquad
              \|P_-\psi\|^2\ge1/4.                            \tag{41}
$$
This tests the subspace and allows superpositions of
different energy eigenstates at the same momentum.
No spectral projection onto a conserved microscopic
parity is assumed. Other fixed thresholds strictly
between 0 and $1/2$ work as well.

Let $e=E_{\rm meet}(J)$ of [the free spin reference](../majorana_odd_weight_20261219/COLLISION.md).
For sufficiently small $e,\mu$,
$$
                        |E_{\rm phys}-e|\le C\mu,
               \qquad \mu=C_0 J\xi/t^4 .                      \tag{42}
$$
Hence for almost every parameter on the
[single schedule](../majorana_odd_weight_20261219/CURVE.md),
if $\mu=o(e)$,
$$
          E_{\rm phys}=(1+o(1))e=J^{-n/(n+2)+o(1)} .
$$
This includes the usual $J^2\xi/t^4\to0$ limit. One may
even take $\xi/t^4=O(J^{-1-n/(n+2)-\delta})$ for any
fixed $\delta>0$ for this measurement. Physical energies
are obtained by multiplying by $\omega t^4$.

## Lower bound

Use $X$ and $H_*$ as in (36). A definite physical momentum
fixes the spin momentum of the perfect projection, by
taking translation to the power $n+6$. Thus the spin
subspace with $X<e$ at that momentum has at most one of
the two product parities, including all origins. A state
at most $E_{\rm phys}$ above the physical ground lies
below $E_{\rm phys}+\mu$ for $H_*$. If this upper bound
is below $e-r$, (37) bounds at least one of the two
norms in (41) by $C\mu(1+1/r)$. Taking $r$ a sufficiently
large constant times $\mu$ proves the lower bound.

## Reverse approximation for a spin eigenvector

For a unit perfect eigenvector $\varphi$ of $X$ with
eigenvalue $a\le E_*/2$ and any $r>0$,
$$
     \|1_{(a+r,\infty)}(H_*)\varphi\|
                           \le C(\sqrt\mu+\mu/r).               \tag{43}
$$
First work in the rotated frame of (39), with
$A=UH_*U^\dagger+\mu=X\oplus g I_Q+R$. For the physical
levels through $E_*$ use the corresponding inclusion $Y$
in (40). Pairing that residual with $\varphi$ on the left
gives $\|\varphi^\dagger Y(\Lambda-a)\|\le C\mu$.
This bounds the part above $a+r$ in this group by $C\mu/r$.

For $A>E_*+\mu$ use $(A-a)\varphi=R\varphi$.
Since $0\le R\le A$, on the range of $A$ we have
$\|A^{-1/2}R^{1/2}\|\le1$, using the zero extension on
its kernel. Consequently the high projection of $\varphi$
has norm bounded by
$$
   \sup_{\lambda>E_*+\mu}\frac{\sqrt\lambda}{\lambda-a}
                       \|R^{1/2}\varphi\| \le C\sqrt\mu ,
$$
by the perfect compression of $R$. Finally the global
circuit estimate in [the proof of (37)](STATES.md) costs
$O(\mu)$ to return to the unrotated physical space.
This proves (43).

## Upper bound

Choose the two free eigenstates attaining the meeting,
with spin momentum fixed and parities opposite. They lift
to perfect eigenstates of $X$ with the **same** one-site
momentum. Indeed on either orbit the translations of a
single-origin vector through $0,\ldots,n+5$ steps are
orthogonal, and the next translation returns it times the
common spin phase. Both cyclic shifts therefore admit all
the same $(n+6)$-th roots of that phase. Take the equal
superposition of the two normalized lifts at any one of
those momenta. By (43) its projection onto $H_*\le e+r$
differs by at most $C(\sqrt\mu+\mu/r)$ in norm. Choose
$r$ a sufficiently large constant times $\mu$ and then
$\mu$ small. Projection retains exact momentum. After
normalization both parity probabilities remain above
$1/4$. Since the physical ground of $H_*$ is at least
$-\mu$, this gives the upper bound in (42).

The estimates compare finite spectral subspaces. They
leave the infrared spectrum at fixed controls open.

Codex GPT-6, 2026-12-19. Analytic proof, no independent review.
