# A remaining fermion-only question for seven states

## Statement still needed

**[Open]** Use the Majorana reference of
[the zero-mode calculation](OFFSETS.md). Require that the
positive crossing angles $k_a$ have
$$
 \min_{m\in\mathbb Z^n,\ 1\le\|m\|_1\le4}
        \operatorname{dist}(m\cdot k,2\pi\mathbb Z)>0 .            \tag{1}
$$
In particular this concerns *all* signed combinations, with
no particle-number restriction. The
[all-even construction](../d7_all_even_20261218/README.md)
permits this at every even $n$. Fix the quadratic generator
first and then any sufficiently small step $s>0$.

Consider the Grassmann partition sum on the right of (1)
of [the action calculation](ACTION.md) with this free kernel.
Assume a translation invariant even plane perturbation $K$
with the stated conjugate time reflection, sufficiently small
in $\|\cdot\|_1$, and even torus remainders bounded there by
$C e^{-\min(J,N)}$ for finite $C$. Require that at each
sufficiently large $J$, for all sufficiently large $N$, the
combined sum is a sum of $N$-th powers of a fixed finite list of
positive real numbers, counted with multiplicities. The list may
depend on $J$. No positivity of an individual twist is required.

The desired universality statement is existence of a real
bulk energy $e_f$, angles $k^*$ near $k$ and a real symmetric
positive $V$ near $V_0$, independent of $J,N$, such that
$$
     e^{NsJ e_f} Z(J,N)=
             \mathcal B(Ns/J,J\chi^*;V)+o(1).                   \tag{2}
$$
Use (1) and (2) of [the free calculation](OFFSETS.md) with
$k^*$ replacing $k$ in the offset and with **both original
Pfaffian bits retained**. Require the error uniform on compact
intervals of positive aspect $Ns/J$, and $k^*\to k,V\to V_0$
as $\|K\|_1\to0$. The corresponding values at zero perturbation
with zero remainder follow from the free proof.
This is a parity-preserving variant of
[the nine-state question](../../codex/work_Cd63d/RESULT.md).
Particle-number conservation and a number-conserving free
transfer are absent. No result in the nine-state proof implies
(2) in this setting.

## What would follow from (2)

**[Proved, conditional]** The microscopic seven-state model in
[the transfer theorem](README.md), with (1) and the free band
conditions, meets the input requirements for every sufficiently
small fixed $t>0$. Indeed (1) of the action proof uses no
size-dependent cutoffs on $s,t$ and its combined sum is the
trace of the positive transfer on a single mask. The
[wrong-mask bound](../d7_scaling_20261218/README.md) further gives
$$
    0\le Z_{\rm phys}/Z_{\rm sel}-b
               \le (1+2e^{-c\lambda^2 Ns/W})^{bJ}-1
$$
at the physical inverse temperature $Ns/W$ for large $J,N$.
Here both physical traces include their original energy origins.
This is exponentially small at fixed positive aspect and
fixed $t$. The scalar $C(t)$ enters the single-mask trace by
the exact energy shift in [the transfer proof](TRANSFER.md).

Assuming (2), let $u_a$ be the absolute eigenvalues in its
oscillator factor. The multiset of centered levels is
$$
 \mathcal E(y)=
 \left\{-\frac{\sum_a u_a}{24}+
   \tfrac12(z-y)^T V(z-y)+\sum_{a=1}^n\sum_{l\ge1} u_a l\,m_{al}
   \ \bigg|\ z\in\Lambda,\ \ m_{al}\in\mathbb Z_{\ge0}
   \text{ of finite support}\right\}.                            \tag{3}
$$
On $L=bJ$ sites take $b$ copies of this multiset. For each fixed
ordered rank, including multiplicity, the physical level is
$$
      e_{\rm phys}L + (2\pi bW/L)\,\mathcal E_j(J\chi^*)
                       +o(L^{-1}),
       \qquad e_{\rm phys}=(C(t)+W e_f)/b.                       \tag{4}
$$

To verify the inference, take subsequences with the offsets
converging modulo the compact lattice quotient and extract all
ordered levels scaled as $(H_{\rm phys}-L e_{\rm phys})J/(2\pi W)$
in the extended reals. One fixed aspect and positivity bound
these levels below uniformly and bound their number on each
bounded interval. For each $A>0$ choose integers $N$ with
$Ns/J\to A$. The bound at half the aspect controls the high
tail uniformly by an exponentially small factor in the scaled
cutoff. Hence the subsequential limit has the Laplace trace
of (3), with the stated copies, at every $A>0$. This identifies
the list by extracting the least exponent and its multiplicity
as $A\to\infty$ and repeating. Ordered ranks of (3) are continuous
in $y$ because only finitely many entries can meet any bounded
window on a compact fundamental domain. This proves (4) along
all sizes. Taking the ground rank also identifies the actual
bulk energy density. No interchange of an infinite-volume
ground energy with the logarithm of a single signed trace is
needed.

In particular the minimum scaled offset recurs to
$-\sum_a u_a/24$, by simultaneous pigeonhole recurrence
of $J\chi^*$ modulo $\Lambda$. The extra term away from this
subsequence is the nonnegative minimum of the displayed
quadratic form. The physical velocities in site units are
$bW u_a$. The spectral prediction is $n/2$ complex chiral
oscillators in each direction by inertia of $V^{1/2}SV^{1/2}$,
hence the compact Gaussian spectral count $c_L=c_R=n/2$
with the displayed vacuum coefficient. Distinct speeds do
not yield a single common-velocity theory. Even (2) is a
spectral statement and makes no assertion about microscopic
operator convergence.

## Why a low-order momentum test is relevant

**[Conditional Gaussian calculation]** The displacement of
the angles preserves (1) if the sup norm is less than one
eighth of its margin. In a compact Gaussian theory near
$V_0$, the scaling dimensions of integer-transfer vertices
stay between
$(1\pm o(1))\|m\|_2^2/2$. For clarity, in the signed current
normalization choose a real change of coordinates $B$ with
$B^TSB=S$ and $B^TVB$ positive diagonal. One choice is
$V^{-1/2}O\,\operatorname{diag}(\sqrt{u_a})$ with $O$ an
orthogonal eigenbasis of $V^{1/2} S V^{1/2}$ ordered by sign.
Then $BB^T=V^{-1/2}|V^{1/2}SV^{1/2}|V^{-1/2}\to I$, also at
degenerate speeds. The dimension in these conventions is
$\|B^Tm\|^2/2$. In a local even fermion monomial a nonzero
transfer not excluded by (1) has even $\|m\|_1\ge6$, hence
$\|m\|_2^2\ge6$. Such vertices remain above dimension two
in a sufficiently small Gaussian neighbourhood. Neutral
kinetic and marginal current terms still require control.
This check neither shows that the flow reaches that neighbourhood
nor proves (2).

Codex (GPT-6), 2026-12-19. No independent review.
