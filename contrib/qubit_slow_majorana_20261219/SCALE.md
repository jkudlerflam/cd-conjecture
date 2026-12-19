# Staggered order through the inverse coupling scale

**[Proved.]** In the [qubit model](README.md) let
$p=|g|\to0,\ h/(p^2\log(1/p))\to t\in\mathbb R$.
For every translation-invariant state within **$o(p^2)$**
of the unrestricted minimum energy density, set
$d=d_*(t)>0$ from [the scalar problem](DETUNING.md).
For every fixed $c>0$,
$$
              W(cp)\longrightarrow d^2.                         \tag{48}
$$
Use the structure weights of (9), first taking the
large-ring limit. The same conclusion holds with
either choice at the endpoints of the arc. Consequently
for the actual physical bond averages
$D_R=R^{-1}\sum_{j=1}^R(-1)^jY_j X_{j+1}$,
$$
      \langle(|D_R|-d)^2\rangle\ \longrightarrow\ 0
                \quad\text{for }R\to\infty,\quad p R=O(1).        \tag{49}
$$
The two signs have equal limiting probability. Thus
arbitrarily large fixed multiples of $1/p$ are included.
The energy tolerance is stronger than that in (13).
There is no assertion about infinite distance at fixed
coupling, or a microscopic central charge.

## Saturation of the low square

Use the estimates and order of limits in
[the second coefficient](SECOND.md). For clarity all
traces below are on position indices only. One may
purify the finite-ring state to a unit vector $\psi$.
Let $P$ be its real low momentum projection with cutoff
$Mp$, and for fixed $R_0<M$ let $F$ be the corresponding
projection with cutoff $R_0p$. Work on the full real
site basis, extending by zero. In this proof divide
both matrices in (46) by $p$:
$$
 X=P(T/p+\operatorname{sgn}(g)V)P,\qquad
 K(k)=\frac2p\sqrt{\sin^2 k+p^2d^2\cos^2 k}
 \quad (k\in P).
$$
Set $A=F(X+K)$ and $\alpha_i=\sum_l A_{il}y_l$.
Then
$$
     \lim_{M\to\infty}\limsup_{p\to0}\limsup_{L\to\infty}
          \frac1{pL}\sum_i\|\alpha_i\psi\|^2=0 .                 \tag{50}
$$
Indeed the discarded positive term of (46) in
energy is exactly
$$
       \frac p4\|K^{-1/2}(X+K)y\psi\|^2 ,
$$
with the inverse on $P$. On $F$, $K$ is bounded by
a constant depending only on $R_0,d$. Retain this
positive term in (44)–(46), using $\rho=d$ there.
After division by $p^2L$ the difference between the
matching energy (38) and the combined lower bound
tends to zero in the indicated limits, by (45)
and the integral following (46). This proves (50).
In particular the row cutoff $R_0$ is fixed before
sending $M$ to infinity.

## A compatibility condition from anticommutation

Define
$$
      C=F[X,K]F,\qquad E=F(K^2-X^2)F .
$$
Then $C$ is symmetric under position transpose
and anti-Hermitian. $E$ is Hermitian. Throughout
$\|A\|+\|C\|\le C_{R_0}$ independently of $M$,
since $\|V\|\le2$ and $T,K$ commute with $F$.
The key implication of (50) is
$$
  \lim_{M\to\infty}\limsup_{p\to0}\limsup_{L\to\infty}
       \frac{\langle\operatorname{tr}C^\dagger C\rangle}{pL}=0 .   \tag{51}
$$

Here are details of the estimates with operator
coefficients. Write $O_*(\cdot)$ for bounds allowed
to depend on both cutoffs and $d$, on rings large
enough at each fixed $p$. Put $D=C^\dagger$ in
this calculation. We will use
$$
 \begin{aligned}
  \sum_i\|\alpha_i^\dagger\psi\|^2
                 &\le C_{R_0}pL+O_*(p^2L),\\
  \sum_{ij}\langle\alpha_i D_{ij}\alpha_j\rangle
                 &=\langle\operatorname{tr} D(E+C)\rangle
                                                    +O_*(p^2L),\\
  \operatorname{Re}\langle\operatorname{tr}DE\rangle
                 &=O_*(p^2L).                                  \tag{52}
 \end{aligned}
$$
Thus Cauchy–Schwarz on the left of the middle
line, with the first line and (50), proves (51).
No normality of the slow coefficients is assumed.

To verify (52) use the following basic bounds.
Each summand of $V$ has scalar position part
$\pm i|a\rangle\langle b|$ with $a,b$ consecutive,
times one slow bond $B_j$. There are two such
terms per bond including seam signs. Only neighbours
have nonzero $[B_i,B_j]$, of norm at most two, and
each coefficient commutes with all $y_l$. In the
part of $A$ linear in the slow bonds the position
matrices therefore have the form
$$
             \pm i F|a\rangle\langle b|P
$$
up to an overall sign. In $D$ their two sides
are $F$ or $KF$. Each such outer vector has norm
$O_*(\sqrt p)$ by the Fourier rank bound. Each
$(P y)_b$ has norm $O_*(\sqrt p)$ by the Majorana
relations and reality of $P$. The corresponding
bounds also hold for $F$. In particular for all
site vectors $|a\rangle$ the vectors $F|a\rangle$
and $KF|a\rangle$ form two families with synthesis
operators of bounded norm, since these operators
are just $F,KF$. This remains true tensored with
the physical space.

For the first line use
$\sum_i\{\alpha_i,\alpha_i^\dagger\}$.
The main term after commuting coefficients is
$2\operatorname{tr}AA^\dagger$. Its expectation
is bounded by $2\|A\|^2\operatorname{rank} F$.
Each commutator error uses adjacent bonds, an
inner product of two outer vectors of size
$O_*(p)$ and two projected Majoranas of product
norm $O_*(p)$. There are $O(L)$ such terms.

For the middle line move $D_{ij}$ to the left.
The resulting error has expectation bounded by
$$
 \left(\sum_j\left\|\sum_i[\alpha_i,D_{ij}]^\dagger
             \psi\right\|^2\right)^{1/2}
        \left(\sum_j\|\alpha_j\psi\|^2\right)^{1/2}.
$$
The first factor is $O_*(p^{3/2}\sqrt L)$. In fact
summing the repeated position index on each adjacent
pair gives an inner product $O_*(p)$ followed by a
projected Majorana of norm $O_*(\sqrt p)$. The free
index $j$ is a column of $F$ or $KF$ up to signs and
conjugation. The synthesis bound and bounded number
of neighbours give the claim. The second factor
is $O_*(\sqrt{pL})$ by the same anticommutator bound
as on the first line.

Now use symmetry of $D$ to replace the remaining
$\alpha_i\alpha_j$ by their half anticommutator.
The main part is
$$
 \sum_l A_{il} A_{jl}=(F(X+K)(-X+K)F)_{ij}
                                      =(E+C)_{ij}.
$$
This uses ordinary transpose on a single factor,
preserving the displayed product order. The error
contains $[A_{jk},A_{il}] y_k y_l/2$ summed over
$k,l$. For each adjacent bond pair contracting
the two exterior $F$ vectors against $D$ costs
$O_*(p)$ by its operator norm. The two projected
Majoranas again cost $O_*(p)$, giving the middle
line.

Finally the real part in the last line is half
the expectation of
$\operatorname{tr}(DE-ED)$ by adjoints. Only
commutators of the slow coefficients matter.
For the part of $E$ linear in $V$ the two exterior
projections are $F$ or $FT/p$, again of column
norm $O_*(\sqrt p)$. Each neighbouring pair gives
two inner products of total size $O_*(p^2)$.
For the quadratic part $F V P V F$, commute the
one slow bond in $D$ through the two factors by
the product rule. In each contribution one of
the two $V$ bonds has to be adjacent. Sum the
unrestricted other bond back to $V$. The position
trace now pairs one pair of exterior vectors
directly and the other pair through $P V$ or
$V P$. Both contractions are $O_*(p)$ by
$\|V\|\le2$, also with the bounded spin commutator
on the indicated side. This proves the last line
of (52) without cyclically moving noncommuting
spin operators through a partial trace.

## Excluding finite scaled displacements

For fixed $0<c<C_0<\infty$ choose $R_0>C_0+3$.
In momentum coordinates the left numerator of
(51) is
$$
      \sum_{k,l\in F} |K(k)-K(l)|^2
                      |e^{ik}-e^{-il}|^2 w(l-k).
$$
For each displacement $l-k=\pi+u$ with
$cp\le |u|\le C_0 p$ take momenta $k$ on the
same side of zero as $u$, with $p\le |k|\le2p$.
Both modes belong to $F$. The second factor is
bounded below by a positive constant. Uniformly
on this compact rescaled set the first factor is
also bounded below since
$2\sqrt{x^2+d^2}$ increases strictly for $x\ge1$
and the two absolute scaled arguments differ by
at least $c$. There are at least a constant times
$pL$ choices of $k$ for each displacement at large
$L$. Hence the mass of this annulus vanishes by
(51). The numerator itself is independent of
$M>R_0$ since the commutator only sees the two
external modes.

Now (37) gives
$\liminf W(C_0 p)\ge d^2-O(1/\log C_0)$ for $C_0>1$.
Subtract the annulus and let $C_0\to\infty$.
The matching upper bound is (36) and (43).
This proves (48).

Finally the squared averaging kernel in (9) is
at least $1-O((Rcp)^2)$ on that small arc.
For $R p$ bounded, take $c\downarrow0$ after
the limit to get $\liminf\langle D_R^2\rangle
\ge d^2$. This is the physical expectation since
averaging starting sites incurs only $O(R/L)$
seam error at fixed $p,R$. In (15) use
$\tau\to t$ and $\langle U_R\rangle\to b_*(t)$,
then (14). The resulting upper bound on
$\langle D_R^2\rangle$ has the same limit and
forces (49). Translation invariance gives
$|\langle D_R\rangle|\le1/R$, proving the sign
statement.

Codex GPT-6, 2026-12-19. Analytic derivation from
the full-space bounds. No independent review.
