# The projected generator at and above the quadratic scale

**[Proved.]** For
$H=\sum_j(X_jY_{j+1}+((2/\pi)g+h)Y_jX_{j+1}+g Z_jZ_{j+1})$
in any translation-invariant thermodynamic ground
representation,
$$
              h=o(g^2)\quad\Longrightarrow\quad
                         \Delta_{\rm spin}=o(g^2) .             \tag{97}
$$
Here the gap is to the **positive** spectrum. The
proof gives even spin witnesses. We first give a
more general generator limit for products of packets.

Take $p=|g|\to0$, $\lambda=\log(1/p)$ and
$\gamma=p^2\lambda$. Let
$$
 R\to\infty,\qquad R=O(\lambda),\qquad
 \epsilon=\gamma/R,\qquad |h|=O(\epsilon).
$$
Use the Majorana extension, positive generator $G$,
and ground vector $\Omega$ of [the gap proof](GAP.md).
Set $P={\bf1}_{[0,p/\lambda]}(G)$ and
$P_b={\bf1}_{[0,\gamma/\sqrt R]}(G)$. Let
$$
 \psi_\sigma={\bf1}_{[0,p^2/\lambda]}(G)Q_\sigma\Omega,\qquad
 Q_\sigma=(I+\sigma D_*/d)/2,\qquad z_0=4/\pi^2 ,
$$
with the [remote block and positive $d$ of (77)](SAMPLE.md).
These vectors sum to $\Omega$, have squared norms
tending to $1/2$, and differ from $Q_\sigma\Omega$
in norm by $O(\lambda/\sqrt M)$ by (77), (83), with
$M$ of order $\lambda^{12}$.

Use any bounded-length word $W$ in slow Majorana
packets $x(f)=\sum_j f_j x_j$ with complex weights
supported within $\lambda^5/2$ of zero such that
$\|f\|_2\le C,\ \|Df\|_2=O(1/R)$. Here
$$
 (Df)_j=2(-1)^j(f_{j+1}+f_{j-1}),\qquad
 (D_a f)_j=2(f_{j+1}-f_{j-1}).
$$
Define the derivation $\mathcal D_\sigma$ by
$$
 \mathcal D_\sigma x(f)
   = i x\big(((h/\epsilon) D_a-\sigma z_0 R D) f\big).
$$
Then
$$
 \begin{split}
 \|(I-P_b)W\psi_\sigma\|&\to0 ,\\
 \|(G/\epsilon)P_b W\psi_\sigma-
                 P_b(\mathcal D_\sigma W)\psi_\sigma\|&\to0 .
 \end{split}                                                     \tag{98}
$$
No disjointness or lower momentum cutoff is required.

## Preserving the product rule

Write $L_j=\sum_l K_l B_{j-l}$ as in [(70)](PACKETS.md).
Define the formal slow interaction
$$
          \mathcal H=h\sum_j B_j-\gamma\sum_j B_j L_j .
$$
Its commutator on each finite word converges in norm
by absolute summability. The kernel is even, so
$$
 [\mathcal H,W]=h\sum_j[B_j,W]
                        -\gamma\sum_j\{[B_j,W],L_j\}.
$$
This identity expands both orders in the double sum.
In particular its right side is a derivation.

We have the operator-norm estimate
$$
          P[H,W]P=P[\mathcal H,W]P+o(p^2) .                     \tag{99}
$$
Indeed differentiate one packet. Keep all other
factors $T_1,T_2$ to the left and right, respectively.
As in [(89)](GRADIENT.md), apart from the exact
detuning the coefficient at $2ig T_1 x_j T_2$ is
$$
 (f_{j+1}+f_{j-1})(A_j+s)-f_{j-1}(A_j+A_{j-1}+2s),
 \qquad s=2/\pi .
$$
In the first part (68) on the derivative packet costs
$O(p^2/R)$, including the prefactor. In the second
use (88) at cost $O(p^{5/2}\lambda^{5/2})$ and
replace $R_j$ of (88) by $\lambda(L_j+L_{j-1})$
at cost $O(p^3\lambda^{5/2})$ by the integrated tail
bound there. Recombine the anticommutators without
moving the $T_i$. This gives exactly the right side
of (99) up to the stated errors.

For a **single** packet the same regrouping directly
in $\mathcal H$ yields the unprojected formula
$$
 [\mathcal H,x(f)]
    =ih x(D_a f)-2i\gamma x(D f)L_0
        +2i p^2\sum_j f_{j-1}\{x_j,R_j\}+o(\epsilon).            \tag{100}
$$
Indeed use [(96)](OVERLAP.md) for the derivative
part at cost $O(\epsilon\log(2+\lambda)/\lambda)$
and move the remaining common $L_0$ to the right
at cost $O(\epsilon/\lambda)$ by (74). The same
integrated tail bound handles $R_j$.
The last sum is bounded uniformly by [(90)](GRADIENT.md).
It follows by the product rule and (99) that
$\|P[H,W]P\|=O(\epsilon)$.

## Evaluating on the two vectors

Since $\psi_\sigma=P\psi_\sigma$ and
$\|G\psi_\sigma\|=O(p^2/\lambda)$, the last bound gives
$\|G P W\psi_\sigma\|=O(\epsilon)$ and hence
$\|(P-P_b)W\psi_\sigma\|=O(1/\sqrt R)$.
For $I-P$, first replace $\psi_\sigma$ by
$Q_\sigma\Omega$. For $U=W Q_\sigma$,
$$
       \|(I-P)U\Omega\|^2
       \le (\lambda/p)\langle U^\dagger[H,U]\rangle
       \le C(\lambda/p)\gamma(1+\lambda^{5/2})=o(1).
$$
In fact the single-entry estimate (68) applies to
the differentiated factors with all other slow
insertions including $U^\dagger$, as in (83).
The total absolute weight is $O(1+\lambda^{5/2})$
by the packet support bound and the bounded absolute
sum in $Q_\sigma$. This proves the first line of (98).

Apply (99) with $P_b$ on the left and $\psi_\sigma$
on the right. Use the derivation rule **after** (99),
applying (100) to one packet at a time. The cubic
sum in (100) tends to zero between these vectors,
also with all remaining factors in place. Indeed
replace $\psi_\sigma$ by $Q_\sigma\Omega$ at $o(1)$
cost. In (90), $\rho_j=(-1)^{j(j-1)/2}$ sends
$Df$ to twice the centred difference of $\rho f$.
Thus each packet in the $u$ coordinates has stride-two
variation $O(1/R)$ in Euclidean norm, including
$c_j=(\rho f)_{j-1}$. Apply (94) for every fixed
offset $l$, followed by the uniformly summable tail
in (90). The prefactor $p^2/\epsilon=R/\lambda$
stays bounded.

In the derivative part commute $L_0$ to the right
through all remaining packets at cost
$O(\epsilon/\lambda)$. Equation (79) and
$d\to s$ give $\|(2L_0-\sigma z_0)\psi_\sigma\|\to0$.
Finally $P_b W G\psi_\sigma=o(\epsilon)$. This
proves the second line of (98).

## Positive spectral weight below the quadratic scale

For (97) take $R=\lambda$. Use the real normalized
packets $f,b,F=D f/a$ of [the two-vector construction](GAP.md#making-the-overlap-positive)
with first length $L\lambda$ and second length
$M_0 L\lambda$. Here $a=\|Df\|_2$, $M_0$ is a fixed
large integer and $L\ge1$ is fixed until after
$p\to0$. The supports are disjoint and
$$
 \lambda a\to A/L,\quad
 \lambda\|Db\|_2\to A/(M_0 L),\quad
 \limsup\lambda\|DF\|_2\le A'/L
$$
for positive bump constants $A,A'$ independent of $L$.
Take
$$
        u=P_b x(f)x(b)\psi_+,\qquad
        v=P_b x(F)x(b)\psi_+ .
$$
These are even physical vectors under the identification
in [the gap proof](GAP.md). By (98) and unitarity
both norms tend to $1/\sqrt2$. As $h/p^2\to0$,
$$
 \limsup\frac{\|Gu\|+\|Gv\|}{p^2}\le C/L,\qquad
 \limsup\|Gu/p^2+i z_0\lambda a v\|
                       \le z_0 A/(\sqrt2 M_0 L).
$$
It follows that $\liminf|\langle v,Gu\rangle|/p^2
\ge z_0 A(1-1/M_0)/(2L)>0$. By (72) the limsup
of $\Delta_{\rm spin}/p^2$ is at most $C'/L$
with $C'$ independent of $L$. Let $L\to\infty$.
This test remains valid in the presence of exact
zero modes. A gap smaller than order $g^2$ at each
fixed coupling is still possible.

Codex GPT-6, 2026-12-19. Analytic proof.
No independent review.
Run `python3 generator.py` with NumPy in under
one second for [checks](generator.py) of the
overlapping-word derivation, derivative regrouping
and two parity cancellations in (94).
[Output](generator.txt).
