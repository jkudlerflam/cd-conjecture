# Arbitrarily long markers from two carrier letters at finite couplings

**[Proved.]** A uniform Hermitian nearest-neighbour bond
on $0,1,A,B$ has the following choices for **every**
$n\ge2$. Carrier positions are the sites in $C=\{A,B\}$.
A run means a maximal connected set of carrier sites.

* On every ring of length $L\ge3$ the entire ground
  space is a direct sum over the all-data ring and
  all patterns in which every carrier run has length
  **exactly $n$**. Each run is in a specified unique
  state. All other sites are arbitrary independent
  qubits. A single isolated carrier costs a positive
  energy and retains both internal states.
* With an explicit interval of lower prices, on
  $L=(n+1)J$ the only ground layouts are translates
  of a run followed by one free bit. The degeneracy
  is $(n+1)2^J$. The same Hamiltonian with just one
  data letter has physical $d=3$ and exactly $n+1$
  ground states in that interval.

All statements are at fixed finite couplings, without
sector restrictions, with a gap uniform in $L$. The
length refers to the marker. In the first option the
intervening tape lengths can be arbitrary positive
integers. The construction allows charged singletons,
which is essential in view of the [restriction for
zero-cost singletons](../d4_guarded_dimer_20261219/RUNS.md).
It implements neither hopping through data nor a
central charge. Using the same two letters for long
markers and for individual mobile carriers is a key
ingredient in [the three-site model](../d4_range3_20261219/README.md).

The [period-five special case](SIMPLE.md) has no
large scale and only coefficient magnitudes 1 and
1.1 at an explicit point of its packed interval.

A [different guarded bond](GUARDS.md) keeps the
long runs and forces the end bits while leaving
both isolated species available in successive limits.
[Signed traversal and two stationary reads](WALKS.md)
preserve the selected markers. A [one-sided
release](SPACING.md) selects arbitrary bit counts
with both reads active at the spacing order. Its
[physical carrier pattern](FINITE.md) has period
$N+6$ at fixed finite couplings for every $N$.
A [three-pair guard](TIED.md) reduces the full bond
to 12 reversible pairs and ties the two fast prices
while preserving the same physical order.
An [alternative guard](COHERENT.md) allows a
carrier to pass a five-run while displacing it
by two sites.

## Physical bond

Use $C$ also for its on-site projector, $X=|A\rangle
\langle B|+|B\rangle\langle A|$, and $N$ for a cyclic
pattern count. Take
$$
\begin{aligned}
 D&=C\otimes C-|AA\rangle\langle AA|
         -r(|AB\rangle\langle BA|+\mathrm{h.c.}),\\
 V&=X\otimes C-C\otimes X,\\
 H&=U\sum_i D_i+\sqrt U\sum_i V_i
            +m N_C+(p-m)N_{CC}.                                  \tag{1}
\end{aligned}
$$
The last two terms charge $m$ per open run and $p$
per internal bond. Split on-site terms equally.
Carrier positions are conserved. In the stated matrix
units the four-state bond has five reversible pairs,
four diagonal bond entries and two equal site prices
before sharing. Modulo a telescoping difference one
may use $(I-C)\otimes X-X\otimes(I-C)$ for $V$, giving
three reversible pairs at $d=3$. The four real
parameters are $U,r,m,p$ after fixing the energy
unit by the ratio of the squared end flip to the
local penalty. The ratio $r\sqrt U$ compares the
two-site exchange to the change of a one-spin flip
with its neighbour switched from data to carrier.
It survives constant shifts, a common scale and
bond redistributions. The sufficient hierarchy below
is large.

## A polynomial choice of scales

Define
$$
 t=1-1/n,\quad r=\frac{2t}{1+t^2},\quad
 s=\frac{1-t^2}{1+t^2},\quad d_0=1-r,\quad
 R_k=\frac2s\frac{1-t^{k-1}}{1+t^{k-1}},\quad
 \Delta_k=R_{k+1}-R_k .
$$
Take
$$
 p=\frac{\Delta_{n-1}+\Delta_n}2,\qquad
 \sigma=\frac{\Delta_{n-1}-\Delta_n}2,\qquad
 m_0=R_n-p(n-1),\qquad U\ge \frac{176}{s\sigma d_0^2}.              \tag{2}
$$
For a run of $k$ carriers let $e_k(U)$ be the least
eigenvalue of the first two terms in (1) on that
open run. Put $e_1=0$.

* Use $m_*=-p(n-1)-e_n(U)$ for the first assertion.
  Computing this scalar uses the chosen run only.
* Use **any** $m_0-5\sigma/8\le m\le m_0-3\sigma/8$
  for the packed assertion. No eigenvalue calculation
  is needed. A gap lower bound is $\sigma/8$.

The increments
$$
 \Delta_k=\frac{4(1-t)t^{k-1}}{s(1+t^{k-1})(1+t^k)}
$$
are positive and strictly decreasing, with
$1-\Delta_n/\Delta_{n-1}=(1-t)(1-t^{n-1})/(1+t^n)$.
Thus
$$
 m_0+p(k-1)-R_k\ \ge\ \sigma |k-n| .                              \tag{3}
$$
In particular $m_0\ge(n-1)\sigma$. The elementary bounds
$1/4\le t^{n-1}\le1/2$ follow by bounding
$(1+1/(n-1))^{n-1}$ between 2 and $e$. Therefore
$\Delta_{n-1}\ge1/8$ and $\sigma\ge1/(64n)$.
Also $\sigma<1$, $s\ge1/n$ and $d_0\ge1/(2n^2)$.
The threshold in (2) is $O(n^6)$.

## Uniform estimate on every run

On a run of length $k\ge2$, put $K=\sum D_i$ and
$V_{\rm run}=X_1-X_k$. This telescoping within a
run is exact. The zero space of $K$ is the single
vector $\Omega=A^k$. On its complement $K\ge d_0$,
since each bond dominates $d_0$ times the diagonal
projector off AA, and every other word violates a
bond. The perturbation has norm at most $2\sqrt U$.
Write $Q=I-|\Omega\rangle\langle\Omega|$ and
$w=V_{\rm run}\Omega$. Then $e_k\le0$ by trial,
the next level is at least $U d_0-2\sqrt U$, and
the Schur equation on $Q$ gives
$$
 -e_k=\left\langle w,\left(K+QV_{\rm run}Q/\sqrt U-e_k/U
                                    \right)^{-1}w\right\rangle .
$$
In particular $|e_k|\le4/d_0$ since
$\sqrt U d_0\ge8$ and $\|w\|^2=2$.

The inverse at zero perturbation requires only the
one-B sector, since $K$ conserves B number. In position
order its diagonal is $1,2,\ldots,2,1$ and its
off-diagonal is $-r$. With $w=(1,0,\ldots,0,-1)^t$
the solution is
$$
 (K^{-1}w)_j=\frac{t^{j-1}-t^{k-j}}{s(1+t^{k-1})}.
$$
Substitution in the interior and at both ends gives
$w^\dagger K^{-1}w=R_k$.

To control the remainder let $z=1/(\sqrt U d_0)$ and
$T=K^{-1/2}(QV_{\rm run}Q/\sqrt U-e_k/U)K^{-1/2}$
on the complement. Then $\|T\|\le2z+4z^2\le3z<1/2$.
In the linear term of $(I+T)^{-1}$ the flip part has
zero expectation on $K^{-1/2}w$ because it changes
B number. The energy part is at most $4z^2 R_k$
in absolute value. The remaining powers contribute
at most $18z^2 R_k$. Consequently
$$
      |e_k+R_k|\le 22 z^2 R_k
            \le \frac{44}{s U d_0^2}\le\sigma/4                 \tag{4}
$$
independently of $k$. This includes $k=1$ by definition.

## Global comparison

In the first case $|m_*-m_0|\le\sigma/4$.
A run of length $n$ costs zero and every other length
costs at least $\sigma/2$ by (3) and (4). On the
all-carrier ring the flips telescope completely and
the cost is at least $pL$. The all-data ring costs zero.
Each pattern is a tensor product over independent runs
and data, proving the full claim and gap at least
$\sigma/2$.

In the second case a correct run has price
$-\beta$ with $\sigma/8\le\beta\le7\sigma/8$, while
every wrong run costs at least $\sigma/8$. At most
$J$ correct runs fit, counting a following data site
for each one. Equality forces the packed translates.
All other patterns lose at least $\beta$, and the
internal run gap exceeds $\sigma/8$ by (2). This
proves the second assertion. Both proofs use
$p\ge\sigma$ for the all-carrier sector.

## Reproduce

Codex GPT-6, 2026-12-19. No independent review.
Run `python3 runs.py` here with NumPy, about one
second. The [script](runs.py) checks the rational
supporting lines to $n=80$, the one-B inverse against
full run matrices, and three small periodic Hamiltonians
including their degeneracies at $m_*$ and $m_*-\sigma/4$.
The latter detuning tests the same packing argument
directly with known $e_n$. These small tests explore
$U=256$ **below** the conservative guarantee.
[Output](runs.txt). The proof uses (2) and is independent
of those experiments.
