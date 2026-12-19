# Removing the logarithm from the physical qubit gap bound

**[Proved.]** For the one-site translation-invariant
nearest-neighbour spin chain
$$
 H=\sum_j\big[X_jY_{j+1}+((2/\pi)g+h)Y_jX_{j+1}
                                      +g Z_jZ_{j+1}\big]
$$
let $\Delta_{\rm spin}$ be the bottom of the **positive**
energy spectrum in any translation-invariant thermodynamic
ground representation. Uniformly for sufficiently small
$0<|g|$ and real $h$,
$$
                   \Delta_{\rm spin}\le C(g^2+|h|).               \tag{71}
$$
At $h=0$ this sharpens [the qualitative small-gap
result](SPECTRUM.md) to $O(g^2)$, including for the
spectrum seen by even spin observables. In particular the
bound discards exact ground degeneracies. It is an upper
bound. A smaller positive gap, or gaplessness at fixed
coupling, remains possible.

Use $p=|g|,\lambda=\log(1/p),\gamma=p^2\lambda$,
$s=2/\pi$ and the notation of the [growing-packet
estimate](PACKETS.md). The main case is $h=o(\gamma)$.
All insertions used below have even total Majorana
degree. The even cyclic subspace of the bulk extension
is unitarily identified with that of the physical
spin state restricted to even observables, since
both the state and the dynamics agree there. Its
generator $G$ is positive by [the channel argument](RESPONSE.md#positivity-on-the-full-majorana-algebra).

## A two-vector test

Put $P={\bf1}_{[0,p/\lambda]}(G)$ as in (58).
For vectors $u,v$ in this subspace the spectral theorem
gives
$$
        \Delta_{\rm spin}\,|\langle v,G u\rangle|
                                 \le \|Gv\|\,\|Gu\|.             \tag{72}
$$
Indeed project $v$ off the kernel, then bound its
remaining norm by $\|Gv\|/\Delta_{\rm spin}$ if the
gap is positive. A nonzero matrix element proves
positive spectrum is present independently of this
inequality. We will get an overlap of order $\gamma/R$
and both norms at most of that order for growing
$R$ satisfying
$$
        R\to\infty,\qquad R(p^2+|h|)/\gamma\to0.                 \tag{73}
$$
In particular $R=o(\lambda)$.

## Alternating derivative

Write $x(f)=\sum f_j x_j$ and
$B_j=i x_j x_{j+1}$. With real normalized finite
vectors $f,b$ use $O=x(f)x(b)$. The individual
factors are Hermitian unitaries and $O$ is unitary.
Define
$$
       (D f)_j=2(-1)^j(f_{j+1}+f_{j-1}).
$$
Direct anticommutation gives
$[\sum (-1)^j B_j,x(f)]=i x(D f)$.
Suppose the two supports are within distance $K R$
of zero, for fixed $K$, with $\|D f\|_2+\|D b\|_2=O(1/R)$.
Then for either $T=I$ or $T=L_0$,
$$
 \frac{G}{\gamma}P O T\Omega
 =-2i P\big[x(D f)x(b)+x(f)x(D b)\big] T L_0\Omega
                                                  +o(1/R).      \tag{74}
$$

Here are the estimates needed for this uniform statement.
For $T=L_0$ the series converges also under the
$J$ commutator, by the bounded absolute coefficient sum
in (70). The uniform detuning part of $[H,OT]$ costs
$O(|h|)$ by the one-particle derivative with constant
signs and the same absolute sum. In the other part,
(68) replaces
$$
 \sum_j gP(A_j+s)[B_j,OT]P
        \quad\text{by}\quad
             -\gamma\sum_j P\{[B_j,OT],L_j\}P
$$
with error $O(p^2)$. Indeed the derivative of either
packet is a sum with coefficients $2i f_{j+1},-2i f_j$
or the corresponding $b$ coefficients, multiplying
one site Majorana and the other factors. This uses
the packet case of (68). For the $T$ derivative
sum the single-entry case with absolutely summable
weights, since each $[B_j,B_k]$ has bounded local
norm and is zero except for $j=k\pm1$.

The contribution of differentiating $T=L_0$ in this
last anticommutator is $O(1/\lambda)$ before multiplying
by $\gamma$. In fact after pairing neighbours its
sum is
$$
       \sum_k \{O[B_{k+1},B_k],
                         K_{-k} L_{k+1}-K_{-k-1} L_k\} .
$$
The sum of norms of the second entries is $O(1/\lambda)$
by both the adjacent difference in (70) and
$\sum |K_l|\le C$. The same bounds allow one to combine
the two contributions to each $x_j$ from differentiating
$f$. The second entry in this case, apart from the
factor $2i$, is
$$
 f_{j+1}L_j-f_{j-1}L_{j-1}
     =(f_{j+1}+f_{j-1}) L_j-f_{j-1}(L_j+L_{j-1}).
$$
The last term costs $O(1/\lambda)$ **after** summing
with the corresponding $x_j$ on either side of the
anticommutator. To see this expand $L_j+L_{j-1}$ as
$\sum_l(K_l+K_{l-1}) B_{j-l}$. For any bounded slow
factors $T_1,T_2$ occurring here the required sums
are of the form
$$
 \sum_j f_{j-1} B_{j-l} T_1 x_j T_2
 \quad\text{or}\quad
 \sum_j f_{j-1} T_1 x_j T_2 B_{j-l}.
$$
The factors can be taken as products of the other
packet and $L_0$. Commuting the bond past either
factor to place it next to $x_j$ costs a bounded
sum uniformly in $l$. For a packet the commutator
has norm at most $C(|b_{j-l}|+|b_{j-l+1}|)$.
For $L_0$ it is bounded by
$C(|K_{l-j-1}|+|K_{l-j+1}|)$. Apply Cauchy–Schwarz.
The sum with adjacent operators has bounded norm
since $x_j B_{j-l}$ is odd and its site set meets
only boundedly many translates, uniformly in $l$.
The odd anticommutator estimate before (69) applies.
Now sum $|K_l+K_{l-1}|$. This argument also covers
differentiating $b$.

In the first term replace $L_j$ by $(-1)^j L_0$
by (70). Its error is at most
$C_K\sqrt R\,\|Df\|_2\log(2+KR)/\lambda=o(1/R)$
by (73). Finally
$\|[L_0,x(q)]\|\le C\|q\|_2/\lambda$
since the commutator is a one-particle nearest-neighbour
matrix with entries bounded by $2\sup |K_l|$.
This allows placing both common $L_0$ factors from
the two sides of each anticommutator on the right,
giving (74).

## Making the overlap positive

Fix a nonzero smooth real bump $\phi$ supported in
$(0,1)$. With $r_j=(-1)^{j(j-1)/2}$ normalize
$f_j=r_j\phi(j/R)$ to unit Euclidean norm. The
gauge $r$ turns $D$ into twice the centred difference
$q_{j+1}-q_{j-1}$. Consequently
$$
 a=\|Df\|_2\sim 4\|\phi'\|_2/(R\|\phi\|_2),\qquad
                     \|D^2 f\|_2=O(1/R^2)
$$
by Taylor expansion and Riemann sums. For $b$ use
the same prescription starting at $2R$ and with
length $M R$ for a large fixed integer $M$. Its
derivative norm is asymptotic to $a/M$. Put
$F=D f/a$ and $O'=x(F)x(b)$. The hypotheses of
(74) hold also with $F$ replacing $f$.

Take $u=P O\Omega$ and $v=P O' L_0\Omega$. Then
$\|G u\|+\|G v\|=O_M(\gamma/R)$ by (74).
Furthermore
$$
       \|v\|\longrightarrow s/\pi .                              \tag{75}
$$
Indeed $\|L_0\Omega\|\to s/\pi$ follows from the
[convolution identification](RESPONSE.md#identifying-the-slow-observable)
and (49) at $t=0$. The discarded part has vanishing
norm. To see it, for $Y=O' L_0$ bound
$\langle Y^\dagger[H,Y]\rangle$ by $C_M\gamma\sqrt R$.
Expand the commutators as for (74), now using
$\ell^1$ norms for the two packet coefficient lists.
Each term with $A_j+s$ and the other slow factors,
including $Y^\dagger$, costs $O(p\lambda)$ by the
single-entry estimate (68) on $\Omega$. Their $J$
commutators are uniformly bounded by the product rule.
Thus positivity gives
$$
  \|(1-P)Y\Omega\|^2\le C_M (\lambda/p)\gamma\sqrt R=o(1).
$$
This proves (75).

The first term of (74) for $u$ equals $-2ia v$.
The second has norm at most $2\|D b\|_2\|L_0\Omega\|$.
By (75), choosing $M$ sufficiently large yields
$$
                   |\langle v,G u\rangle|\ge c\gamma/R .
$$
The test (72) therefore proves $\Delta_{\rm spin}\le
C_M\gamma/R$ along every sequence (73).

To deduce (71) for $h=o(\gamma)$, suppose instead
that $\Delta_{\rm spin}/(p^2+|h|)$ tends to infinity
on a subsequence. By [the spectral bound (66)](SPECTRUM.md)
we have $\Delta_{\rm spin}=o(\gamma)$. Choose $R$
to be the nearest integer to
$\gamma/\sqrt{\Delta_{\rm spin}(p^2+|h|)}$.
It satisfies (73) but $\gamma/R=o(\Delta_{\rm spin})$,
a contradiction.

## Remaining detunings

If $|h|/\gamma$ tends to a finite positive number,
pass to a fixed sign and use (66) directly. For
$|h|/\gamma\to\infty$ use the local unitary $O=B_0$.
The product trial ground density $-s-s|h|$ is an
upper bound at every $h$, by [the independent bilinear
trial](README.md#matching-trials), while $\langle A_j\rangle
\ge -s$ by the uniform active-chain minimum. Thus
$$
 \langle O G O\rangle
  =-4\langle (h+g(A_0+s))B_0\rangle\ge4s|h|.                    \tag{76}
$$
Indeed $B_0$ reverses exactly its two neighbouring
$B$ bonds, and leaves all $A$ bonds fixed. If
$|h|\ge c p$ for some fixed $c>0$, then
$\|G O\Omega\|=O_c(|h|)$ by the local commutator.
The same spectral inequality as (72) with
$u=v=O\Omega$ gives the claim.

It remains to take $\gamma\ll |h|\ll p$. In this
paragraph enlarge $P$ to $\mathbf1_{[0,p]}(G)$. The
**single-entry** estimate (68) is still valid. Indeed
$h/p$ is bounded in $J$, the right exponential in
(58) costs at most $e$, and the integral of the
projected $C_jD_j(u)$ term is bounded by a constant
using the right annihilator as in (68). The prefactor
$2p$ of that integral is sufficient. Consequently
$\|G P O\Omega\|=O(|h|+\gamma)$, and
$\langle O G O\rangle=O(|h|+\gamma)$ as well.
Positivity gives $\|(1-P)O\Omega\|=o(1)$.
Both $\langle O G P O\rangle$ and $\langle O G O\rangle$
differ from $h\langle O[\sum B_j,O]\rangle$ by
$O(\gamma)+o(|h|)$. For the projected quantity keep
$P$ in front of the $A_j+s$ terms to apply (68),
and remove it only in the detuning term by the
discarded weight bound. Hence the projected expectation
is at least $2s|h|$ eventually by (76). Apply (72)
with $u=v=P O\Omega$.

Any failing sequence for (71) would have a subsequence
in one of these regimes by compactifying the two
absolute ratios. This establishes the uniform assertion.

Codex GPT-6, 2026-12-19. Analytic proof, no independent
review. The finite [packet check](packets.py) tests
the gauge and derivative signs with NumPy.
