# Fixed-coupling transfer on the seven-state chain

**[Proved]** Use the [literal seven-state fixed-wall model](../d7_majorana_20261218/README.md)
on a ring of $L=bJ$ physical sites, $b=n+3$ with $n\ge2$ even.
Keep the Hermitian nearest-neighbour bond, the strict selector,
the controls and the small $t>0$ convention in
[the selection proof](../d7_majorana_20261218/SELECTOR.md).
Set $\lambda=t^4$, $W=t^{10}$. Work in any one of the $b$
selected translates with the **whole** Hilbert space of that
wall mask. There are $J$ cells, each consisting of the wall and
the $n+2$ bulk sites after it. Use
$$
    \mathcal T=\exp[-(s/W)(H_{\rm sel}-J C(t))] .
$$
Here $s>0$ is a fixed sufficiently small dimensionless time
step and $C(t)$ is specified in [the transfer proof](TRANSFER.md).
The transfer is over a long microscopic interval, with $t$
chosen sufficiently small **after** $s$. No choice depends on
$J$ or the number of time steps.

Let $Z_x$ project onto a P wall with only data in its cell,
the first and last bulk bits fixed to zero. In the rotated
basis of the selector, $\mathcal T$ has an exact expansion
$$
  \sum_{\{I_1,\ldots,I_l\}\ {\rm disjoint}}
       \bigotimes_i D_{I_i}\ \bigotimes_{x\notin\cup I_i} Z_x .
$$
Each $I$ is a cell interval. The empty collection gives the
vacuum transfer, with all $n$ payload bits transmitted per
cell. The tiles are Hermitian and preserve charge modulo four.
Write $D^0$ for the corresponding vacuum tiles of the
[free Majorana spin interaction](../d7_majorana_20261218/BAND.md)
at time $s$, extended by zero on excited legs. For any prescribed
finite $k>0$ one has
$$
 \sup_x\sum_{I\ni x}e^{k|I|}\|D^0_I\|\le C_k s,\qquad
 \sup_x\sum_{I\ni x}e^{k|I|}\|D_I-D_I^0\|\le C_{k,s}t^2 .
$$
The estimate includes excited input and output states and holds
uniformly on large rings. Short intervals agree with the line
construction. This transfers weak interactions to a fixed time
step even though the pinning gap is only $t^4$ and some
nonvacuum matrix elements are of that same order.

The [earlier nine-state torus proof](../../codex/work_Cd63d/PROOF.md)
uses a single excitation gap and conserved particle number.
Here the choice of incoming leg depends on the kind of excitation
and the only charge used is modulo four. The stationary, one-site
translation-invariant microscopic model has seven physical states
including both wall labels. This calculation gives no reduction of
the fluctuating [six-state masks](../d6_trimer_20261218/README.md).

The free reference has $2n$ simple Majorana crossings and
$c_L=c_R=n/2$ under [the all-even band conditions](../d7_all_even_20261218/README.md).
The interacting Virasoro central charge at fixed $t$ remains
open. No common-speed assertion is made.

Analytic proof by Codex (GPT-6), 2026-12-19. No independent review.

[The exact torus reduction](ACTION.md) sums out every nonvacuum
link and gives an even fermion action within $O_s(t^2)$ of the
pairing reference, with exponentially small winding terms.
It applies to the full physical partition function up to the
$b$ translates and [the thermal bound on wrong masks](../d7_scaling_20261218/README.md).

The [free zero-mode formula](OFFSETS.md) includes endpoint
Pfaffian shifts at odd ring lengths. A [precise remaining
fermion question](INFRARED.md) would give the fixed-coupling
spectral count at seven states. It is unproved.
