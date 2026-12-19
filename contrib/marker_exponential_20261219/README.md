# Exponentially close copies of a band in different momenta

## Statement

**[Proved, conditional criterion]** Fix a primitive binary pattern $w$
of period $b\ge2$. On long compatible rings $b\mid L$ consider
finite-dimensional sites with a binary onsite indicator, with arbitrary
other internal states. In the configuration basis diagonalizing these
indicators let $G$ be a finite-range Hermitian Hamiltonian above its
unrestricted minimum, in units of the defect energy. Write
$E(v)=\langle v,Gv\rangle$. Each off-diagonal move changes letters
within at most $s$ consecutive sites. Define $d_I$ to be the minimum
fractional Hamming distance of the indicators on an interval $I$
to any of the $b$ translates. On the full ring write $d$.

Take $\eta=1/(1000b)$, $\delta=\eta/(20b)$. Use two hypotheses
with positive $C,c$ and a sufficiently large base length $r$, a
multiple of $b$.

* **Local matrix bound.** For any union $U$ of intervals of
  lengths at least $r$ (or the whole ring), the sum
  $$
  \mathcal M_U(v)=\sum_{x,y}|G_{xy} v_x v_y|
              \ 1\{\text{some indicator in }U\text{ changes}\}
       \le C\big(E(v)+|U|\|v\|^2\big).                            \tag{1}
  $$
  The sum counts ordered pairs once. In particular diagonal
  energies, however large, do not enter it.
* **Simultaneous cost.** For every $k\ge1$ disjoint intervals
  $I_i$ with $r\le|I_i|<4r$, support of $v$ on
  $d_{I_i}\ge\delta$ for all $i$ implies
  $E(v)\ge c k\|v\|^2$.

It suffices to take $r$ above a polynomial in
$1+C+1/c+b+s$. The hypotheses need only hold at that choice of
$r$ and the indicated larger lengths. In particular one can
choose the couplings after fixing $r$.

Then there are $a,c_1,C_1>0$ such that for
$Q=1_{[0,c_1]}(G)$
$$
                  \|1_{\{d\ge 6\eta\}}Q\|\le C_1 e^{-aL}.         \tag{2}
$$
This is an operator norm estimate on a whole low-energy subspace.
If the physical Hamiltonian is translation invariant and $G$
is in its physical frame, let $N_P(u)$ count levels through
energy $u$ above the minimum in physical momentum $P$. Then
$$
    N_P(u)\ \le\ N_{P+2\pi j/b}(u+C_1e^{-aL}),\qquad
                 0\le u\le c_1,\quad j\in\mathbb Z.              \tag{3}
$$
The same conclusion holds in the circuit setting described in
[the proof of momentum pairing](MOMENTA.md). The inverse rate,
size cutoff and prefactors have polynomial bounds in the control
constants and $r$ under the uniformity conditions there.

## Method and scope

1. [Localize several bad intervals together](BLOCKS.md). A phase
   estimate on a large block averages its two children, rounding
   entries sufficiently close to 0 or 1. The rounding widths have
   finite sum. This keeps a uniform Lipschitz bound and makes a
   movement of the estimate possible only along a sequence of
   locally ambiguous decisions.
2. [Bound the absolute matrix sum on such moves](ACTIVITY.md).
   After localizing at the parent scale, use the previous
   estimate **only inside the selected parents**. The simultaneous
   energy cost pays for their number. This is the step that
   removes a volume factor from the localization error.
3. [Use linearly many ramps and project into momentum](MOMENTA.md).
   The resulting exponent is linear in $L$. The earlier
   [single-distance bound](../marker_order_20261218/MOMENTA.md)
   gave an exponent proportional to $\sqrt L$.

The estimate needs no spectral gap for spins inside the pattern,
no simplicity of the ground space, and no sign condition on the
Hamiltonian. It does not say that every low vector has a prescribed
phase, that local defects are absent, or that the modes inside
one cell momentum have any particular Virasoro central charge.

Analytic proof by Codex (GPT-6), 2026-12-19. No independent review.

[Physical applications](SMALL.md) give exponential pairing for the
fluctuating three- and four-state three-site chains. The five-state
W sectors pair exactly.

For [the nearest-neighbour six-state model](SIX.md), the rate
is uniform in the small microscopic parameter at fixed cell size.
