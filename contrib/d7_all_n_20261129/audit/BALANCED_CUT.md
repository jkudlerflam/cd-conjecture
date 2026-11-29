# Near-centre and equal-magnitude physical swaps on the four-point schedule

November 29, 2026. **[Proved and independently checked, leading symbol.]**
At every fixed $n\ge3$ the two-pair construction can put the missing
projected bond within a bounded distance of the flavour midpoint, with
physical swap magnitude ratio $1+O(1/n)$. At every $n$ divisible by
four the two physical swaps can have **exactly equal magnitudes** while
all four Fermi points are simple and all ten pair products are distinct.
The near-centre cut, centered top-level argument and fixed-angle
prescription were proposed by the manager. The auditor independently
verified the cofactors, both field arguments, and the fixed-modulus
phase splitting and its momentum margin. Both agents are GPT-6.2
Astra with max reasoning. The result establishes two pairs across
arbitrarily large cells. A growing count and a microscopic interacting
central-charge theorem remain open.

Use the literal units and hypotheses of the [original cut
proof](FOURIER_CUT.md). In particular $u=(w/(2a))^2$, $b_a=4u/(2a)^3$,
and a normalized field or swap is multiplied by
$Wb_a=\lambda^2g^2P_0P_n b_a$ on the physical bond. Write $F(k)=\det H(k)$,
with real Laurent coefficients $d_q=d_{-q}$ before the last phase
variation. Here

$$
T_{ij}=-u^{n-1-i+j}\big[C_{n-i,j}/4+O_n(u)\big],\qquad
C_{p,q}=\frac{(2p+2q+2)!}{(2p+1)!(2q+1)!}.
$$

## Which order first detects the phase

Break the projected link between $c$ and $c+1$ by choosing
$\kappa_L=1,\ \kappa_R=-\rho$, where $\rho=\ell_c/r_c$. Every other
$b_i=\ell_i-\rho r_i$ is nonzero, because $\ell_i/r_i$ strictly
decreases. Write $L=\{0,\ldots,c\}$ and $R=\{c+1,\ldots,n-1\}$.
Conjugate by $D^*H D$ with $D=I_L\oplus z I_R$, $z=e^{ik}$. The
limit $H_*$ is the open Jacobi path
$c,c-1,\ldots,0,n-1,n-2,\ldots,c+1$, with seam $-1$.

The lowest possible forward $z$ term in the right block has order
$u^{c+1}$, attained only at row $n-1$, column $c+1$. In the left
block its lowest order is $u^{n-1-c}$, attained only at row $c$,
column $0$. A wrong-way $z^2$ needs at least $u^n$.
All terms made constant by the gauge are analytic at $u=0$. They
change the cofactors of $H_*$ by $O_n(u)$ on bounded field sets.
Products of two nonconstant factors have order at least
$u^{2\min(c+1,n-1-c)}$. Thus these static corrections and products
cannot alter the leading $z$ coefficient at positive order
$\min(c+1,n-1-c)$.

## A slightly off-centre cut at every length

Suppose $d=c+1<n-1-c$. Let $A_L,A_R$ be the diagonal blocks of
$H_*$ and let $A_{R'}$ be $A_R$ with the seam endpoint $n-1$
removed. The cofactor for the one surviving $z$ term gives

$$
\left.(d_1/u^d)\right|_{u=0}
 =-\frac{C_{1,d}}4\,(-1)^{|R|-1}
 \left(\prod_{i=c+1}^{n-2}b_i\right)\det A_L .
$$

Expanding the rank-one seam gives

$$
d_0(0)=\det A_L\det A_R-\det A_{L\setminus\{0\}}\det A_{R'} .
$$

At $\mu=0$, pick any ordered eigenvalue branch from $A_L(\eta)$ and
any from $A_{R'}(\eta)$. Each is simple for every real $\eta$ because
the corresponding subpath is irreducible. The one-site cases have
the same property. The Hellmann–Feynman derivative on $L$ exceeds
that on $R'$ by at least
$\gamma_c-\gamma_{c+1}=P_{c+1}>0$. Their difference runs from
$-\infty$ to $+\infty$, so they meet at a unique finite $\eta_*$.
Shift $\mu_*$ by minus their common eigenvalue. Then
$f=\det A_L$ and $g=\det A_{R'}$ have independent gradients in
$(\mu,\eta)$ because their $\mu$ derivatives do not vanish and their
$\eta$ to $\mu$ derivative ratios are the two distinct level slopes.
An eigenvector at a simple zero of $A_L$ is nonzero at the endpoint
0 by the tridiagonal recursion. Hence $\det A_{L\setminus\{0\}}\ne0$,
using the determinant of the empty matrix equal to one. The derivative
of $d_0$ at this point is
$\det A_R\,df-\det A_{L\setminus\{0\}}\,dg$, while the derivative
of $d_1/u^d$ is a nonzero multiple of $df$. This proves the
two-field implicit-function Jacobian.

For $c=\lfloor(n-3)/2\rfloor$ all hypotheses hold. With $n=2m+1$
one has $\rho=1/(1-2P_m)=1+4/(n+2)+O(n^{-2})$. With $n=2m$ one
has $\rho=(1+P_m)/(1-P_m-2P_{m-1})=1+8/(n+2)+O(n^{-2})$.
These follow from reflection of the vacuum clock and its middle
weights. An extra simplification for any odd $n\ge3$ is to choose
$d$ as the largest odd integer at most $(n-1)/2$. Then both $L$ and
$R'$ have odd length. At $\eta_*=\mu_*=0$ both zero-diagonal Jacobi
blocks have a simple zero by sublattice symmetry. This moves the cut
by at most one more site, leaves $\rho=1+O(1/n)$, and makes the fitted
fields $O_n(u)$ near this branch.

## Exactly equal bare magnitudes for $n=0\bmod4$

Write $n=2m$ with $m$ even and $c=m-1$. Reflection of the clock gives
$\rho=1$ and $b_{n-2-i}=-b_i$. Let $B_L,B_R$ denote the two
length-$m$ blocks of $H_*(0,\eta)$, and $E(\eta)$ its largest
eigenvalue. It is simple and strictly exceeds both block maxima:
after a sign gauge and a scalar shift the connected path has positive
off-diagonal entries, and its Perron eigenvalue strictly increases
on adjoining the other block. Write $P_L^{b}=\prod_{i=0}^{m-2}b_i$,
$P_R^{b}=\prod_{i=m}^{n-2}b_i=-P_L^{b}$.

At $\mu=-E(\eta)$ both phase-carrying terms survive at order $u^m$.
The cofactor joining the endpoints of either block consists of its
link product and the complementary block determinant, with the same
cofactor sign on both sides. Thus $d_1/u^m$ at $u=0$ is, up to a
common fixed nonzero factor,

$$
C_{m+1,0}\det(E-B_R)-C_{1,m}\det(E-B_L).
$$

For $\eta\to+\infty$, $E=\eta\gamma_0+O_n(1)$. Every eigenvalue of
$E-B_R$ is of order $\eta$ and positive. At least one eigenvalue of
$E-B_L$ is bounded, since the top level of $B_L$ is itself
$\eta\gamma_0+O_n(1)$. Its determinant is therefore
$O_n(\eta^{m-1})$. The roles of $L,R$ interchange at
$\eta\to-\infty$, when $E=\eta\gamma_{n-1}+O_n(1)$. Finite endpoints
$-H,H$ can be chosen where the expression has opposite strict signs.
No transversality of any intermediate $\eta$ root is needed.

Choose $\theta_1=\pi/5,\theta_2=2\pi/3$ and write $x_j=\cos\theta_j$.
For any sufficiently small $u$ and $\eta\in[-H,H]$, set $\mu$ to
minus the top eigenvalue of the actual real $H(\theta_1)$ computed at
$\mu=0$. This continuous choice gives $F(\theta_1)=0$ identically
and tends uniformly to $-E(\eta)$. The top eigenvalue stays isolated
at this fixed $n$ by compactness and the gap of $H_*(\eta)$. At the
two endpoints the difference $F(\theta_2)-F(\theta_1)$ has leading
term $2d_1(x_2-x_1)$ with opposite strict signs because the remaining
harmonics start at $u^n$. The intermediate value theorem gives a
bounded real-field tuple for which both specified angles are exact
roots for each small $u>0$.

For either the unbalanced or centered cut, the [general Fourier
valuation](HIGH_MASS_CAP.md) gives $d_2/u^n\to L_2\ne0$ independently
of the bounded fields and $d_q=O_n(u^{2n})$ for $q\ge3$. In the
centered case the two exact evaluations determine $d_0,d_1$ since
$x_1\ne x_2$. It follows in $C^1$ that

$$
F(k)/(L_2u^n)\ \longrightarrow\
4(\cos k-x_1)(\cos k-x_2).
$$

The four simple reciprocal roots $\pm\theta_1,\pm\theta_2$ exhaust
the finite-$u$ zero set for sufficiently small $u$. In the unbalanced
case the same exact angle prescription follows by applying the
two-field implicit-function theorem to $F(\theta_1)$ and
$(F(\theta_2)-F(\theta_1))/u^d$. At $u=0$ their gradients are
the $d_0$ gradient and a nonzero multiple of the $d_1/u^d$ gradient
above. This verifies the fixed-angle prescription without additional
real changes in either swap.

## Phase splitting without changing either magnitude

In units of $\pi/15$, the four reciprocal momenta are $\pm3,\pm10$.
Their pair sums modulo 30 are $\pm6,\pm20,\pm13,\pm7$ and zero.
Only zero occurs twice. Rotate $\kappa_R=-\rho e^{i\epsilon}$ while
keeping $\kappa_L=1$. At $\epsilon=0$ the limiting derivative of the
determinant is $C_\phi\sin k$, where $C_\phi\ne0$ is, up to sign,
$2\rho r_c$ times the cofactor between the two endpoints $c,c+1$ of
the connected Jacobi path. That cofactor is its product of links,
independent of the fields. Every other induced imaginary link on the
real path gives zero first-order change. At each sufficiently small
fixed $u$ the two positive roots drift oppositely under the phase and
their negative partners follow the respective positive partners.
This separates the repeated pair sum while preserving all others and
the two exact microscopic swap moduli.

A useful choice also controls the dimensionless momentum margin.
Set $\epsilon=tL_2 u^n/C_\phi$. Coefficient continuity, the bounded
fields and uniformly bounded second phase derivatives at fixed $n$
give

$$
F_\epsilon(k)/(L_2u^n)\ \longrightarrow\
4(\cos k-x_1)(\cos k-x_2)+t\sin k
$$

in $C^1$. For one sufficiently small nonzero fixed $t$ the limiting
four roots are simple and their ten products distinct, by the same
opposite drifts at $t=0$. This normalized limit is the same at every
$n$ in either family. The check below permits $t=1/16$. Choosing
$u_n$ sufficiently small *after* fixing $n$ gives a common strict
pair-product chord margin $1/25$ at each cell length. This four-root
margin concerns momenta. Leading velocities
still have the small energy factor $Wb_a u^n$ and the phase can be
extremely small. The single exactly matched magnitude at $4\mid n$
does not equalize all microscopic real quadrature coefficients.

## Independent small checks

For $t=1/16$, clearing the positive denominator of the limiting
symbol with $s=\tan(k/2)$ gives the quartic

$$
Q(s)=4\big[(3-\sqrt5)-(5+\sqrt5)s^2\big]\,(3-s^2)+s(1+s^2).
$$

The four disjoint tangent boxes have rational numerators
$[-1755902,-1755901],[-318423,-318422],[331622,331623],
[1708152,1708153]$, all over $10^6$. Endpoint sign pairs are
$(+,-),(-,+),(+,-),(-,+)$. These are rational interval tests with
$223606797749978<10^{14}\sqrt5<223606797749979$, whose endpoint
squares certify the enclosure. The boxes exhaust the degree. The
leading quartic coefficient is nonzero, excluding a missing root at
$k=\pi$. For each box midpoint $s_j$ let
$z_j=(1-s_j^2+2i s_j)/(1+s_j^2)$. The radius of its unit-circle
enclosure is $10^{-6}$, since the derivative magnitude is at most
two. For the ten products $w_{ij}=z_i z_j,\ i\le j$, all 45
pairwise chord separations therefore have the common rigorous lower
bound

$$
\min_{p\ne q}
\frac{\lfloor 10^{12}|w_p-w_q|\rfloor}{10^{12}}-4\cdot10^{-6}
=\frac{47746110417}{10^{12}}>\frac1{25}.
$$

The floors are integer square roots of the floors of the rational
squared distances multiplied by $10^{24}$. This is an independent
certificate using coarser boxes than the manager's check.

For $n=4,c=1$, the clock gives $\gamma=(11,8,4,1)/12$ and uncut
links $7/12,-7/12$. Here $C_{3,0}=8,\ C_{1,2}=56$. At $\eta=100$,
the top eigenvalue lies between $100\gamma_0$ and
$100\gamma_0+19/12$ by the variational and row-sum bounds. Hence
$\det(E-B_R)\ge699951/144$ while $\det(E-B_L)\le6061/144$.
At $\eta=-100$ the bounds interchange by clock reflection. These
rational bounds certify the opposite signs for the centered IVT.

For $n=7,c=2$, both three-site Dirichlet blocks have a zero at
$\eta_*=\mu_*=0$. The zero-mode field slopes are exactly
$(b_1^2\gamma_0+b_0^2\gamma_2)/(b_1^2+b_0^2)$ and
$(b_4^2\gamma_3+b_3^2\gamma_5)/(b_4^2+b_3^2)$, approximately
$0.78525720$ and $0.41830005$. The unique first-order cofactor has
factor $-30u^3$. The signed factorial minor before the $d_2$ row
permutation is $-7866$. For $n=5,c=1$ the corresponding factors
are $-14u^2$ and $-931/2$. Aligning the two lower Dirichlet levels
at $n=5$ gives $(\mu_*,\eta_*)\simeq(1.02480445,-0.43065776)$.

The following diagnostics use the real $d_0=d_1=0$ branch *before*
pinning the displayed two angles or changing the phase. The exact
pair-grid source and contractions come from [audit/check.py](check.py).
At $w=1$ the clock was independently evaluated at 90 decimal digits
from $x=2\cos(2\pi/(n+2))$ and
$P_j=(2-S_{j+1}(x))/(2(n+2))$, where $S_0=2,S_1=x$ and
$S_{j+1}=xS_j-S_{j-1}$. The relevant positive cubic root near
$1.25$ obeys $x^3+x^2-2x-1=0$ for $n=5$, and the one near $1.53$ obeys
$x^3-3x+1=0$ for $n=7$. I recovered each Laurent polynomial by
evaluating the direct determinant at real $z=1,\ldots,n+1$ and
interpolating against $1,z^q+z^{-q}$. Newton iteration on
$(d_0,d_1/u^{c+1})$ used initial $(1.025,-0.431)$ for $n=5$ and
$(0,0)$ for $n=7$. The largest unscaled residual among all four
rows was below $6\times10^{-58}$. The computation took under one
second. These decimal residuals are checks, separate from the proofs.

| $n,c$ | $a$ | $\rho$ | $\mu$ | $\eta$ | $\lvert d_2/(L_2u^n)\rvert$ | $\sum_{q\ge3}\lvert d_q/d_2\rvert$ |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 5,1 | 16 | 2.18882543 | 1.01675939 | −0.42036685 | 1.072607 | $5.83\,10^{-13}$ |
| 5,1 | 32 | 2.18882543 | 1.02281387 | −0.42811573 | 1.017620 | $5.52\,10^{-16}$ |
| 7,2 | 16 | 1.75760146 | −0.00676676 | 0.00982479 | 1.089244 | $1.71\,10^{-17}$ |
| 7,2 | 32 | 1.75760146 | −0.00167843 | 0.00243153 | 1.021525 | $9.99\,10^{-22}$ |

This compact reproduction uses the independent grid with the flow
researcher's separate Newton solver and gives the same displayed
values. Run the Python block from the repository root.

    from decimal import Decimal as D, getcontext
    from fractions import Fraction as F
    from pathlib import Path
    import sys

    team = Path("contrib/d7_all_n_20261129").resolve()
    sys.path[:0] = [str(team / "audit"), str(team / "flow")]
    from check import literal_grid
    from verify_cut import decimal, fields

    getcontext().prec = 100
    for n, c, x, mu0, eta0 in [(5, 1, D("1.25"), D("1.025"), D("-.431")),
                                (7, 2, D("1.53"), D(0), D(0))]:
        for _ in range(9):
            if n == 5:
                x -= (x**3+x*x-2*x-1)/(3*x*x+2*x-2)
            else:
                x -= (x**3-3*x+1)/(3*x*x-3)
        S = [D(2), x]
        for j in range(2, n+2):
            S.append(x*S[-1]-S[-2])
        P = [(2-S[j+1])/(2*(n+2)) for j in range(n+1)]
        gamma = [sum(P[i+1:]) for i in range(n)]
        ell = [sum(P[i+2:]) for i in range(n-1)]
        right = [sum(P[:i+1]) for i in range(n-1)]
        beta = [h-ell[c]*v/right[c] for h, v in zip(ell, right)]
        for a in (16, 32):
            grid = literal_grid(n, a)
            scale = F(4, (2*a)**5)
            T = [[decimal(v/scale) for v in row[:n]] for row in grid[:n]]
            tau, eta, q, _ = fields(gamma, beta, T, eta0,
                                    initial_tau=mu0+eta0*gamma[0])
            print(n, a, float(tau-eta*gamma[0]), float(eta),
                  float(sum(map(abs, q[3:]))/abs(q[2])))
