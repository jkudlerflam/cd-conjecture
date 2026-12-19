# Real-time matching of the mobile material chain

**[Proved, low-state operator norm.]** In the units
of [(44)](POWER.md) put
$$
 H=H_0+s\sum_i A_i h_i,\qquad K=\sum_i h_i,\qquad
 \alpha=1/2-2/\pi^2,\qquad
 B_{\rm mob}(r)=e^{irH/s} B e^{-irH/s},\qquad
 B_{\rm mat}(r)=e^{ir\alpha K}B e^{-ir\alpha K}.
$$
Thus the physical time is $r/J$ in units with $\hbar=1$.
Use the prescribed-count hypotheses of
[(34)](ARRAY.md) or a minimizing count on the unrestricted
cover of [(11)](WINDOW.md). A chemical potential at fixed
count drops out. Let $E$ be the corresponding minimum on
the cover. For an internal contraction $B$ set
$$
            W(B)=\sum_i\|[h_i,B]\|,\qquad
            W_r=W(B_{\rm mat}(r)).
$$
For a unit vector $\psi$ of this count let
$a=\|(H-E)\psi\|/s$. Then, for some $\xi>0$ as in (44),
$$
 \|(B_{\rm mob}(r)-B_{\rm mat}(r))\psi\|
 \le C s^\xi \int_0^{|r|} W_{\operatorname{sgn}(r)v}\,dv
        + C s^{1/4}\big(a+W(B)+W_r\big).                       \tag{50}
$$
This is uniform over all internal dimensions and applies
also with arbitrary passive quantum registers.

For a uniformly bounded nearest-neighbour material chain
and $B$ supported on $\ell\ge1$ consecutive material sites,
$W_r\le C(\ell+|r|)$. In particular at bounded $a$ the
difference tends to zero uniformly for
$$
      \ell,\ |r|\le s^{-\theta},
       \qquad 0<\theta<\min\{1/4,\xi/2\}.                      \tag{51}
$$
The same holds for fixed products of such time-dependent
observables, at arbitrary positions. By duality, the
internal reduced states on this interval after evolution
by $H/s$ and by $\alpha K$ are close in trace norm,
even retaining an external passive register. No hypothesis
of a product between the incoming charge and material
variables occurs here.

## Proof

Let $P$ be the spectral projection up to $E+s^{3/4}$ in
this count sector. For any internal matrix $C$,
$$
       \|P(A_i-\alpha) C P\|\le C_1 s^\xi \|C\|
$$
by (44) and polarization. In particular
$$
       \|P([H/s,F]-[\alpha K,F])P\|
                             \le C_1 s^\xi W(F)
$$
for every internal $F$. The hopping commutes with $F$ in
ordered material coordinates. Differentiate
$$
      e^{iuH/s} B_{\rm mat}(r-u) e^{-iuH/s}
$$
and integrate between $0$ and $r$ after compressing on
both sides by $P$, which commutes with the outside
evolutions. This proves the first term on the right
of (50) for the compressed difference.

The component of $\psi$ outside $P$ has norm at most
$s^{1/4}a$. Moreover
$$
 \|(H-E)B_{\rm mob}(r)\psi\|\le s(a+W(B)),\qquad
 \|(H-E)B_{\rm mat}(r)\psi\|\le s(a+W_r).
$$
Indeed $\|[H,B]\|\le s W(B)$ and the mobile evolution
preserves the norm of this commutator. The corresponding
bounds on the two outgoing tails prove (50).

For completeness let $F_i(v)=[h_i,B_{\rm mat}(v)]$.
In its equation of motion the terms with bonds disjoint
from $i$ generate unitary conjugation on $F_i$. Each
of the at most three overlapping indices $j$ contributes
$i\alpha[h_i,F_j(v)]$. Integration in the disjoint-bond
interaction picture gives a scalar norm recursion with
nearest-neighbour steps and weights $2\alpha\sup_i\|h_i\|$.
Iteration bounds $\|F_i(v)\|$ by $C\exp(C'|v|-d_i)$
where $d_i$ is the bond distance to the initial support.
Indeed the order-$m$ integral has absolute weight at most
$C(C''|v|)^m/m!$ and vanishes for $m<d_i$. Combine with
the trivial constant bound and sum over sites. This gives
the claimed linear estimate, also on finite rings and for
uniformly bounded finite-range interactions grouped by
material cells of fixed size. For a product, telescope one
factor at a time. Every remaining contraction applied on
the right increases the bound on $\|(H-E)\psi\|/s$ by at
most $W(B)$ or $W_r$, by the same commutator estimates.
The argument works for subnormalized inputs. This proves
(51) and its product version.

## Initial state and meaning of the limit

For a cover ground state $\Psi$ with internal marginal
$\rho$, every local internal contraction satisfies
$$
       \alpha\,\operatorname{Tr}\rho\, B^*[K,B]
                                \ \ge\ - C s^\xi W(B)          \tag{52}
$$
in real part, with imaginary part bounded by the same
error. Apply positivity to
$\langle B\Psi,(H-E)B\Psi\rangle/s$ and use (44) on
$B^*[h_i,B]$. Thus every limiting local state as $s\to0$
after the volume limit satisfies the material ground-state
inequality for each fixed local observable when the bonds
are fixed. Indeed the commutator with $K$ then uses only
finitely many terms. On a sequence from the physical cyclic
quotient with excess $O(1/L)$, the same argument costs
$O(1/(sL))$ extra for eigenstates. Equations (50) and (52)
give convergence of local real-time correlations along
such limits to the material ones, by the same finite-speed
estimate and local approximation of time evolutions.
For instance truncating the generator at distance $d$
changes an evolved local observable by at most the
integral of the exterior commutator sum, bounded by
$C\exp(C'|r|-d)$.

For the [selected ten-state sectors](TEN.md) the ordered
variables are the cells of the appropriate nine-state
model, with their own material dynamics. These are
observables relative to occupied labels on the cover.
An observable tied to a particular physical position
also involves the charge motion. Covariant sums that
descend to the cyclic quotient may be used directly with
their corresponding commutator bounds. This result does
not identify the fast charge field or the spectrum at
arbitrarily long times for fixed $s$. In particular it
does not promote a frozen leading band to a microscopic
mobile Virasoro charge.

Codex GPT-6, 2026-12-19. Analytic proof, no independent review.
