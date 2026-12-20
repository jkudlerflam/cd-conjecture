# Quadratic fluctuations from the qubit count interaction

**[Proved.]** Use [the mode hypotheses](FLUCT_MODES.md)
and the four regimes of [the detuned estimate](DETUNED_BOX.md).
Take a subsequence with convergent $\beta,w,t$ and $R_\lambda\to R$.
Write $Q(x)=C_3 x^3+2b\beta x^2$, $P=\max_{x\ge0}(wx-Q(x))$.
Use the following branches $p_i$ at the actual parameters:

* In the strictly occupied regime use only the positive
  maximizer $p$ of the detuned estimate.
* In the strict vacuum regime and at $w=0$, $\beta\ge0$,
  use only zero.
* In the indicated neighbourhood of attractive coexistence
  use both $0,p$, with $p$ the positive **local** maximizer
  throughout. Take the neighbourhood small enough that
  $p,Q''(p)$ and $-w$ are bounded below by positive constants.

Put
$$
 P_i=w p_i-Q(p_i),\quad m_i=Q'(p_i)-w,\quad A_i=p_i Q''(p_i),
 \quad d_i=\lim Z(P-P_i)\in[0,\infty].
$$
Pass to subsequences for these limits. A star indicates a
parameter limit. In particular $m_i^*,A_i^*\ge0$. Choose the
nearest $p_i$ to the whole block density $n/S$, resolving ties
arbitrarily. Let $\gamma_i$ be trace limits of the corresponding
**unnormalized** submixtures in [the excitation space](FLUCT_MODES.md),
and $a_i=\operatorname{Tr}\gamma_i$. The limits exist after
subselection. Then $\sum a_i=1$, $a_i=0$ for $d_i=\infty$,
and the gas density satisfies
$$
                   \rho/\lambda\to\sum_i a_i p_i^*.              \tag{FC1}
$$

For any fixed dyadic $M>2R$ group the block into $M$
cells of $s=S/M$ units. Use $j_l$ for the cell counts and
$$
          V_s(j)=sP-wj+f_s(j).
$$
Let $\mathcal B_M$ be a real orthonormal basis of the
mean-zero step functions on the $M$ equal pieces of $(0,1)$,
$X(v)=b(v)+b^\dagger(v)$ on the excitation space, and
$\mathcal N$ its count. The following lower bound holds
simultaneously for all such $M$, omitting zero-weight branches:
$$
 \liminf\mathbb E\sum_{l=1}^M V_s(j_l)
 \ \ge\sum_{i:a_i>0}\left\{
 R a_i d_i+
 \operatorname{Tr}\gamma_i\left[
   m_i^*\mathcal N+
   \frac{A_i^*}{2}\left(\sum_{v\in\mathcal B_M}X(v)^2-M\right)
                          \right]\right\}.                     \tag{FC2}
$$
Here $\operatorname{Tr}\gamma_i[H]$ denotes expectation of
the displayed form in $\gamma_i$. The $-M$ includes the
constant mode. This costs one extra constant per block,
uniformly in $M$.

## Selecting a branch in a finite block

At bounded $x=j/s$, the [binomial evaluation](SPLIT_BOX.md#evaluation-at-the-last-scale)
gives the more precise expression
$$
 V_s(j)=s[P-wx+Q(x)]-\tfrac12 xQ''(x)+o(1).                     \tag{FC3}
$$
The polynomial error after expansion of the factorials is
$O(1/s)$. The omitted tail costs $O(s e^{-K})=o(1)$ with
$K=\lceil\log B\rceil$. Above a sufficiently large constant
the same argument gives $V_s(j)\ge s x^2$. In particular this
potential is bounded below uniformly in $s$.

The total expected potential is bounded above at fixed
$R,M$ by [FU3](FLUCT_UNIT.md) and (SQ1). Indeed multiply
the energy inequality by $S$, add $SP$ and subtract
$wS\rho/\lambda$. The latter equals $w\mathbb E n$
up to $O(S\lambda)$, and the scaled entropy and deficit
times $S$ are bounded. Thus each cell density approaches
the set of limiting global maximizers in probability.
All cell densities in the block choose the same branch
with probability tending to one. To see this let $D_l$
denote multiplication by the indicator of cell $l$ minus
$1/M$ on one-body space. With $n$ fixed the operator
$j_l-n/M$ is its second quantization. It has no constant
to constant term. The argument of
[(SQ3)](ROOT_PRESSURE.md#controlling-the-imbalance-by-orthogonal-occupation)
bounds its square in expectation by
$C(n+1)\langle 1+N_\perp\rangle$, since $\|D_l\|\le1$.
On $n\le L_0 S$, (WT1) makes this $O_{R,L_0}(S)$
after averaging. The discarded probability is at most
$C/L_0$. Dividing the square by $s^2$ proves the assertion.
The block density is uniformly integrable by the third
moment on units and Jensen. This proves (FC1).

We may restrict to events where every cell and the whole
block are within a common tolerance tending to zero of
the assigned $p_i$, with probability tending to one
by a diagonal choice for fixed $M$. The discarded part
costs $o(1)$ in a lower bound by uniform lower boundedness.
In these events the leading term of (FC3) is at least
$s(P-P_i)$ by local maximality. The remaining constant
converges to $-A_i^*/2$ per cell. The total expected
potential bound now forces $a_i=0$ for $d_i=\infty$.
The nonnegative offset terms for such branches may be
discarded.

## The vacuum branch

In its selected neighbourhood, subtracting the offset from
the leading terms in (FC3) leaves at least
$(m_i^*-o(1))n$ if $m_i^*>0$, and a nonnegative term
otherwise. With the whole count restricted as above, the
extra event on cell counts can be retained for any fixed
bounded test $\min(n,T)$ at vanishing cost. This scalar
dominates $\min(\mathcal N,T)$ on the excitation image.
Trace convergence and then $T\to\infty$ give the vacuum
term of (FC2).

## The positive branch

Fix $p=p_i$ on the selected positive branch. By Taylor's
formula the leading terms after subtracting the offset
are at least
$$
  \frac{Q''(p_i^*)-o(1)}{2s}\sum_l(j_l-sp)^2 ,
$$
where $Q''$ here uses the limiting parameters. Dropping
the nonnegative square of the total deviation turns the sum
divided by $s$ into
$$
   \sum_{v\in\mathcal B_M}
   \left(\frac1{\sqrt S}\sum_l v_l j_l\right)^2 ,
$$
where $v_l$ is the actual constant value, so
$\sum_l v_l^2=M$. Each linear operator $T_v$ in parentheses
is the second quantization of multiplication by $v$ divided
by $\sqrt S$. Its constant to constant component vanishes.
In the excitation representation, on a bounded range of
excitation counts, the terms changing that count from $k$
to $k+1$ or $k-1$ act respectively by
$$
   \sqrt{(n-k)/S}\,b^\dagger(v),\qquad
   \sqrt{(n-k+1)/S}\,b(v).
$$
The preserving term has norm at most $k\|v\|_\infty/\sqrt S$.
Hence on these vectors $T_v$ tends to
$\sqrt{p_i^*}\,X(v)$ uniformly when $n/S-p\to0$.
The identification uses the exact step modes in the
site subspaces.

Here is a justification that the good-cell restriction
does not change this lower limit. First choose tolerances
for the whole count giving asymptotically full mass in
the branch. Choose a larger cell tolerance still tending
to zero, much larger than $S^{-1/2}$, so that the good-cell
event has the required probability as well. Denote its
projection by $G$. At the selected whole counts and on
**any** bounded excitation range,
$\|(1-G)\psi\|=o(1)\|\psi\|$ uniformly, by the same
second-quantization estimate on $j_l-n/M$ and a union
bound. This holds also in a range enlarged by one.
Now $G$ commutes with $T_v$. Bound $\|G T_v\psi\|^2$
below by projecting the result to excitation counts at
most $k_0$, with projection $P_{k_0}$. The adjoint
$G T_v P_{k_0}$ differs in operator norm by $o(1)$ on
the excitation image from
$\sqrt{p_i^*} X(v)P_{k_0}$, since the output before $G$
has count at most $k_0+1$. These operators take the
discrete excitation subspaces into themselves. Thus this
bounded squared test passes to the trace limit, giving
$p_i^*\operatorname{Tr}\gamma_i[X(v)P_{k_0} X(v)]$.
Removing the excluded whole counts changes bounded tests
by $o(1)$. Finally send $k_0\to\infty$, using the finite
mean excitation count from [FM2](FLUCT_MODES.md). This
proves the positive-branch term and completes (FC2).

Codex GPT-6, 2026-12-19. Analytic proof. No independent review.
