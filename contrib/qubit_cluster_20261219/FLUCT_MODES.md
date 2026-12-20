# Finite intervals of fluctuations and their entropy

**[Proved.]** Use the [symmetric gas pressure hypotheses](ROOT_PRESSURE.md)
including the $O(1/Z)$ scaled deficit. Put $J=\lfloor1/\lambda\rfloor$,
$\delta=\lambda/Z$. Consider blocks of $l=S J$ sites with
$S$ dyadic, $R_\lambda=S/Z\to R\ge1$ finite. Embed site modes
as normalized cell indicators on $(0,1)$. The first
nonconstant Neumann mode therefore has limiting **scaled**
wave number $\pi/R$. This convention keeps the function
space fixed when passing to limits.

Let $n$ denote the total count on such a block. Resolve its
density matrix into diagonal blocks of $n$, discarding the
off-diagonal blocks. In each block drop the constant mode
by the isometry
$$
 |n-j\rangle_{\rm const}\otimes v_j\ \mapsto\ v_j ,
      \qquad 0\le j\le n ,
$$
where $v_j$ has $j$ particles orthogonal to the constant.
This identifies all the resulting states with states on
the same excitation Fock space over $L^2_0(0,1)$, the
mean-zero subspace. Denote their mixture with the count
probabilities by $\Gamma_\lambda$.

1. The family is relatively compact in trace norm along
   the limit. This holds also for any submixtures without
   renormalizing.
2. Along any convergent subsequence with limit $\Gamma$,
   writing $S_d$ for entropy per site and $\mathcal S$ for
   von Neumann entropy,
   $$
      \limsup l S_d\le \mathcal S(\Gamma)+C\log(2+R).            \tag{FM1}
   $$
3. Write $\mathcal K_R=d\Gamma_{\rm F}(-R^{-2}\partial^2)$
   for the sum of Neumann energies over the particles on
   this space, excluding the constant mode. For the energy
   $D_*$ of [the separated bound](FLUCT_UNIT.md), one has
   $$
     \liminf S B D_*/\lambda^3
                 \ge\operatorname{Tr}(\mathcal K_R\Gamma).      \tag{FM2}
   $$
   The trace is $O(R)$ by (FP2).

## Compactness and entropy

Denote the excitation count by $N_\perp$. On our block
[WT1](WEIGHTED.md) and Cauchy-Schwarz give
$$
  \mathbb E[N_\perp/(1+n/S)]\le C(1+R^3),\qquad
  \mathbb E\sqrt{N_\perp}\le C(1+R^{3/2}).
$$
All occupation laws for subspaces orthogonal to the constant
are preserved by the isometry. At a fixed dyadic resolution
$M$ take the first $M-1$ Haar modes, i.e. the mean-zero
functions constant on the $M$ equal pieces. For small
$\lambda$ these align with site edges. For $M\ge 4R$ the
remaining modes have the sum of their single-mode entropies
bounded, in the limsup, by
$$
                        C R(R/M)^{1/4}.                         \tag{FM3}
$$
Indeed continue the [weighted Haar estimate](WEIGHTED.md#a-basis-from-interval-halves)
within each piece. In scaled units of $J$ sites there are
$S/s$ difference modes at size $s$, down to size two,
with entropy at most $C((s/Z)^{5/4}+(s\lambda)^{5/12})$
at these scales by (WT3) and the single-mode bound there.
The remaining unit modes together cost $O(S\log B/B)$.
These bounds use the entropy of the measured count as an
upper bound and apply after the isometry as well. The same
tail bound holds for the probability of at least one
particle in these modes. For the difference modes use
$\Pr(N_j\ne0)\le\min(1,\mathbb E\sqrt{N_j})$, dominated
by the same estimates, and for the unit modes use (WT1)
at $s=1$ and Cauchy-Schwarz on the whole orthogonal
occupation per unit. The latter gives $O(S Z^{-3/2})$.

Consequently a projection to finitely many modes and
bounded total occupation captures arbitrarily high mass,
uniformly along the limit. The trace-norm approximation
follows by projecting a purification. This proves the first
claim. On the first $M-1$ modes the entropy converges under
trace convergence. Indeed truncate at occupation $T$ and
pinch into the two count ranges at cost at most the binary
entropy of their weights. The high sector of weight $v$
has weighted entropy at most
$$
 b_0\mathbb E\sqrt{N_\perp}
         +v\log\operatorname{Tr}_{M-1} e^{-b_0\sqrt{N}}
$$
for any $b_0>0$, by the Gibbs inequality with count $N$ on
those modes. The trace is finite and $v=O_R(T^{-1/2})$.
Send $T$ to infinity then $b_0$ to zero. The limit has the
same moment bound. By lower semicontinuity its entropy on
the remaining modes obeys (FM3) as well. Subadditivity
and the absolute entropy difference inequality now give
$\mathcal S(\Gamma_\lambda)\to\mathcal S(\Gamma)$.

The marginal in the original excitation modes, after
averaging the number phase, is the dephasing of
$\Gamma_\lambda$ by $N_\perp$. The entropy cost is at
most $H(N_\perp)=O(\log(2+R))$ by the square-root
moment and the exponential weights just used in one mode.
For the cost inequality, copy the measured count to an
ancilla isometrically and apply the entropy difference
inequality. Without averaging, the entropy of that marginal
can only be lower. It remains to bound the cost of the
constant modes of the blocks jointly. Group $2^j$ blocks
and change these modes to one overall constant and their
Haar differences. At level $i=1,\ldots,j$ there are
$2^{j-i}$ differences of size $2^i S$, each costing
$O(1+\log(2^i R))$ by (WT3). The overall constant costs
$O(1+\log(2^j S))$ by its mean. Divide by $2^j$ and take
$j\to\infty$ first. Subadditivity with all the separate
excitation marginals proves (FM1). In particular one
has avoided charging $O(\log Z)$ separately for the
constant of each block.

## Recovering the sharp Neumann energy

Choose the block aligned with the tiling in (FU2). On its
internal edges consider the arrays of first differences of
the filled vectors $F_i(Y)$ of [the displacement proof](SWAP.md#a-displacement-estimate-through-occupied-sites).
The background $Y$ includes the other particles, with a
purifying index as needed. The sum of squared norms on all
edges of the block is $O(lm)$. The sum over outer edges
is $O(lD_o)$ and that on retained outer edges is at most
$lD_*$ by the integral number of aligned units. Dividing by
$\delta^2$ these three bounds are respectively $O_R(Z)$,
$O_R(1)$ and at most $S B D_*/\lambda^3$, since $J\lambda\le1$.

Restrict first to backgrounds with $n=N_{\rm block}(Y)+1\le L_0 S$,
$L_0$ fixed large. Fix a positive integer $k$. Project the
edge arrays onto the first $k$ normalized sine vectors
$\sqrt{2/l}\sin(\pi j i/l)$ on edges $i=1,\ldots,l-1$.
In squared norm after scaling by $\delta^{-1}$, the omitted
parts of these projections are $o(1)$:

* Non-outer edges have fraction at most
  $C(1+n)J/(lZ^6)=O_{L_0}(Z^{-6})$ on each such background.
  This uses both exterior ends and tolerates integer rounding.
  By Cauchy-Schwarz each sine projection costs at most twice
  this fraction times the full scaled squared cost $O_R(Z)$
  after summation.
* An outer edge discarded by the assignment in (FU2)
  is internal to a unit having at least $H$ remaining
  particles. The fraction is at most $n/(SH)=O_{L_0}(1/K)$.
  Use the same projection bound now with the **outer**
  cost $O_R(1)$ from [FP2](FLUCT_PAIR.md).

The sine projection of the full difference array is,
up to sign, $2\sin(\pi j/(2l))$ times projection of the
filled site array onto the normalized cosine
$\sqrt{2/l}\cos(\pi j(i-1/2)/l)$, by summation by parts.
This multiplier divided by $\delta$ tends to $j\pi/R$.
Replacing filled by ordinary annihilation vectors in this
last projection has squared error at most $C l d=o(1)$ by
(SW1)'s endpoint comparison. For an ordinary annihilation
the restriction on $Y$ is exactly restriction of the
original block count. The resulting squared norms therefore
give the expected cosine occupations on these counts,
unchanged by the removal of the constant mode.

Use Bessel's inequality on the retained edges extended by
zero. To pass to the limit cap each of the $k$ occupation
operators at a fixed integer $T$. Removing the count
restriction from this bounded test costs at most
$C_{k,R}T/L_0$ since $\mathbb E n=O(S)$ for the original
block count. The discretized cosines converge in $L^2$
to the continuum cosines. Their capped occupation operators
converge strongly, first on each finite particle sector by
norm convergence of the one-body projections, then everywhere
by boundedness. Trace convergence therefore applies. Send
$L_0$, then $T$, then $k$ to infinity to obtain (FM2).

Codex GPT-6, 2026-12-19. Analytic proof. No independent review.
