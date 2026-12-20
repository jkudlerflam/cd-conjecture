# Pressure and density control at the square root of the logarithm

**[Proved.]** Use the staggered symmetric gas of
[the detuned box theorem](DETUNED_BOX.md) in any of the four
regimes there. Write $B=\log(1/\lambda)$, $Z=\sqrt B$,
$J_1=\lfloor1/\lambda\rfloor$. Then
$$
 P-O(\log B/B)\ \le\ B\Pi_u(z,\tau)/\lambda^3
                       \ \le\ P+O(1/Z).                         \tag{SQ1}
$$
For any translation-invariant bulk states up to a number phase
with pressure deficit $O(\lambda^3/(BZ))$, one has
$$
           W_Z\le C/Z,\qquad S_d\le C\lambda/Z,
                    \qquad M_3\le C/Z,
$$
in [the weighted mode](WEIGHTED.md) and
[unit interval notation](ROOT_UNIT.md). The count conclusions
of the detuned box theorem hold on $sJ_1$ sites at every
dyadic integer $s\le c_0 Z$ for some fixed $c_0>0$, with
$s$ for $R$. In particular this includes the two-component
estimate (DB1). All statements take the thermodynamic limit
first, at bounded scaled temperature including zero.

## Controlling the imbalance by orthogonal occupation

Return to the [binomial split calculation](SPLIT_BOX.md#one-split-including-the-nonconvex-region).
The parent has $2sJ_1$ sites, total count $n$ and left count
$j$. Put $X=n/(2s)$, $V=X(1+\min(X,K))$, $K=\lceil\log B\rceil$.
For the centered split error
$T=f_s(j)+f_s(n-j)-f_{2s}(n)$ we proved
$$
 \mathbb E_{\rm bin} T=0,\quad \mathbb E_{\rm bin} T^2\le C V^2,
 \qquad T\ge -C V\quad(X>M_0).
$$
The first two use the fair binomial law at fixed $n$.
The last is pointwise. For $X\le M_0$, the same comparison
with the central value gives the pointwise bound
$$
                     T\ge -C(1+(2j-n)^2/s).                    \tag{SQ2}
$$
Indeed the squared distance of the binomial variable from
the center has mean $n/4$ and the second differences are
$O(1/s)$ in this region.

Write $a,d_-$ for annihilation in the constant mode and
the normalized difference of the two half-interval constants.
On the $n$-particle subspace the operator $2j-n$ has form
$$
             a^\dagger d_- + d_-^\dagger a + H_{\rm rest},
$$
where $H_{\rm rest}$ is the left minus right population
in modes orthogonal to the two half constants. This follows
by taking their normalized sum and difference. For a vector
$\chi$ in this sector,
$$
 \|(2j-n)\chi\|^2
       \le C(n+1)\langle\chi,(1+N_\perp)\chi\rangle .            \tag{SQ3}
$$
In fact the squared norms of the first two terms use the
operators $(n_a+1)n_-$ and $n_a(n_-+1)$, and
$H_{\rm rest}^2\le n N_\perp$. For $\chi$ orthogonal
to the constant-mode Fock space one can drop the one at
the cost of a factor two. Thus (SQ2) on the error vector
costs only $C\langle N_\perp\rangle$ on the indicated sectors.

## Summing the errors

One extra moment is needed for weighted Cauchy-Schwarz:
$$
                  \mathbb E[(1+X)V^2]\le C .                    \tag{SQ4}
$$
At a single unit this follows from (IM2) through count
$C_0K$ and the bound $K^2 M_3=O(K^2 B^{-1/3})$ above it
from [the unit comparison](ROOT_UNIT.md). It holds for any
average of unit counts. Indeed put
$g(x)=(1+x)x^2(1+\min(x,K))^2$. For numbers of mean $x>0$,
those at least $x/2$ contribute at least half the mean.
Since $g(y)/y$ increases and $g(x/2)\ge g(x)/32$, their
mean contribution to $g$ is at least $g(x)/32$. Apply this
pointwise to the measured subinterval counts and average.

Write $\psi=P_0\psi+\chi$ for projection onto the parent
constant-mode Fock space and its complement. Let
$$
        U=W_Z+1/Z,\qquad e_s=s\lambda+s^3 U/B .
$$
By (WT1) the squared norm of $\chi$ weighted by $1/(1+X)$
is at most $C e_s$. The contribution on $P_0\psi$ is zero
by the binomial mean. Its cross term with $\chi$ costs
$C\sqrt{e_s}$ by the binomial second moment and (SQ4).
The negative part on $\chi$ at $X>M_0$ costs at most
$C\sqrt{e_s}$ by the pointwise lower bound and (SQ4).
Here both vector weights in each count sector are bounded
by the full probability as before. At $X\le M_0$ use
(SQ2)–(SQ3) on $\chi$, at cost $C e_s$ by (WT1).
Consequently the loss in (DS3) is at most
$$
                      C(\sqrt{e_s}+e_s)/s .
$$
For dyadic $s<S$ the sum is bounded by
$$
 C\left(\sqrt\lambda+\lambda\log(2S)
                      +\sqrt{S U/B}+S^2 U/B\right).
$$
Choose $S\le c_0 Z$. Taking $c_0$ small and using Young's
inequality on the square root bounds this by
$\kappa W_Z/2+C/Z$ with $\kappa$ of (SU1).

## Pressure and counts

Insert [the one-unit inequality](ROOT_UNIT.md) and keep
the high-count term $cM_3$ unchanged. The
[last binomial evaluation](SPLIT_BOX.md#evaluation-at-the-last-scale)
still costs $O(1/S)$ since the discarded exponential tail
is $O(1/B)$. With the same $Q_0$ as there, this gives
$$
 Bm/\lambda^3+\beta d/\lambda^2\ge
       \mathbb E Q_0(X_S)+\kappa W_Z/2+c M_3-C/S,
       \qquad X_S=N_S/S .
$$
The scaled entropy term in the pressure is $t S_d/\lambda$.
Choose $\xi$ in [the weighted entropy estimate (WT2)](WEIGHTED.md)
so this consumes at most $\kappa W_Z/4+C/Z$. Use the
[long packet lower bound](CUBE_ROOT.md#a-longer-packet).
Since $G_0(x)=P-wx+Q_0(x)\ge0$, the largest dyadic
$S\le c_0 Z$ proves (SQ1) and the asserted cost bounds.
For every smaller dyadic $S$, $\mathbb E G_0(X_S)\le C/S$.
The [polynomial argument](DETUNED_BOX.md#the-two-minima)
proves the stated count conclusions.

Codex GPT-6, 2026-12-19. Analytic proof. No independent review.
