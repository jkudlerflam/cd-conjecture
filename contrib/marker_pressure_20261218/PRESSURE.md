# The inverse map and a single-tilt thermal criterion

**[Proved]** Work with the finite-alphabet bond and conventions
[here](README.md). Put

$$
 \begin{aligned}
 P_T(\mu)&=\lim_{L\to\infty}\frac TL
       \log\sum_{M=0}^L e^{\mu M/T} Z_{L,M},\\
 a_T&=\lim_{L\to\infty}\frac TL\log Z_{L,0},\\
 Q_T(s)&=\lim_{M\to\infty}\frac TM
            \log\sum_{L\ge M}e^{-sL/T} R_{M,L}.
 \end{aligned}
$$

$\mu$ is an additional marker potential and $s$ penalizes length.
Any existing physical marker energy is part of $h$.
Open physical intervals give the first two limits by deleting one
bounded bond and iterating, and closing a ring changes their total
$T\log Z$ by at most $J$. The following statements are at fixed $T>0$.

## The trace boundary is separated

Write $z=q/(d-q)$. For every $M$ including zero,

$$
 \binom LM z^M e^{-4JM/T}
 \ \le\ \frac{Z_{L,M}}{Z_{L,0}}
 \ \le\ \binom LM z^M e^{(4J+2w)M/T}.                         \tag{3}
$$

Indeed in one fixed marker pattern delete all incident bonds at
the $M$ positions, at norm cost at most $2JM$. Perform the same cut
in the marker-free word space. The remaining traces have identical
interactions on all other sites and their ratio is exactly $z^M$.
Restore both sets of bonds by eigenvalue comparison on the individual
compressed spaces. For the lower bound the sum of compressed traces
is at most the full fixed-count trace, by scalar Jensen on each block.
For the upper bound restoring the off-diagonal motion costs at most
$2wM$ by (1). This proves (3). Summing gives

$$
 T\log(1+ze^{(\mu-4J)/T})
 \le P_T(\mu)-a_T\le
 T\log(1+ze^{(\mu+4J+2w)/T}).                               \tag{4}
$$

Thus $P_T(\mu)>a_T$ for every finite $\mu$. It is a finite continuous
convex function, with limit $a_T$ at $-\infty$ and unbounded at
$+\infty$. Every subgradient at finite $\mu$ is strictly positive by
comparison with a point further left. In particular the map is
strictly increasing onto $(a_T,\infty)$.

For fixed $M\ge1$ combine (2) and (3). Up to positive factors
depending on $M,T$ but independent of $L$, the rooted coefficient is
$\binom{L-1}{M-1}Z_{L,0}$, since
$(M/L)\binom LM=\binom{L-1}{M-1}$. Also
$T\log Z_{L,0}=La_T+O(J)$ by the open cut estimate and its iteration
on multiples of $L$. Therefore the fixed-$M$ length series converges
**exactly** for $s>a_T$. The boundary itself is divergent.
Finite choices at $L<3$ do not affect this or the limit.

## Canonical pressure at every density

For any sequence $M/L\to x\in[0,1]$ there is a common limit
$F_T(x)=\lim (T/L)\log Z_{L,M}$. It is continuous and concave,
including at the endpoints, and convergence to $F_T(M/L)$ is
uniform in $M$. To see this, cut the physical chain into open
$k$-site blocks and one remainder of size $<k$. All blocks conserve
marker count. If $u_j>0$ is the $j$-marker open $k$-site trace,
the count trace of $m$ uncoupled blocks is the coefficient at the
prescribed total count in $(\sum_{j=0}^k u_j z^j)^m$.
The limit per physical site at density $x$ for these blocks is

$$
 F_{T,k}(x)=\frac Tk
 \max_{\pi_j\ge0,\ \sum\pi_j=1,\ \sum j\pi_j=kx}
       \left[\sum_j\pi_j\log u_j-\sum_j\pi_j\log\pi_j\right].
$$

Indeed the multinomial theorem and Stirling's estimate give this
upper bound with vanishing error from polynomially many types.
For a lower bound round an optimizing type to $m$ integer block
counts. Adjusting the target total by $o(m)$ takes at most $o(m)$
single changes of count by one, since every count $0,\ldots,k$ is
available. At the endpoints the same construction starts from the
pure empty or full type. Give the bounded remainder any feasible
count leaving the rest in range. This proves the formula for every
sequence, by continuity of the objective and compactness of the
simplex. The value function is concave by mixing types and continuous
also at the endpoints by compactness and mixing with endpoint types.

Restoring the bonds, including the closing link, costs at most
$J(\lfloor L/k\rfloor+1)$. Hence every subsequential limit at $x$
is within $J/k$ of $F_{T,k}(x)$. Letting $k$ grow proves uniqueness
and uniform approximation of the continuous concave limit by these
functions. Compactness of $[0,1]$ then gives uniform convergence over
counts by contradiction. In particular $F_T(0)=a_T$ and

$$
 P_T(\mu)=\max_{0\le x\le1}\{F_T(x)+\mu x\}.
$$

By (2) the same canonical limit holds on all rooted sequences with
$M\ge1$, even if $M/L$ tends to zero. The discrepancy per physical site
is bounded by $(4w+T\log L)/L$.

## Inversion

For $s>a_T$ the pressure per marker exists and equals

$$
 Q_T(s)=\sup_{0<x\le1}\frac{F_T(x)-s}{x}.                    \tag{5}
$$

For a lower bound take lengths with $M/L\to x>0$.
For the upper bound choose $\eta>0$ such that $F_T(x)-s<-\eta$
for all sufficiently small $x$. Uniform convergence in count bounds
the terms with $L>KM$ by $e^{-\eta L/(2T)}$ for $K$ large. Their
summed exponential rate per marker tends to $-\infty$ as $K$ grows.
For $M\le L\le KM$ the maximum determines the rate since there are
only $O_K(M)$ summands. This proves (5).

Taking $s=P_T(\mu)$ gives $Q_T(s)\le-\mu$ with equality at any
maximizer of $F_T(x)+\mu x$, which has $x>0$ by (4).
Consequently

$$
 \boxed{Q_T(P_T(\mu))=-\mu,\qquad
         P_T(-Q_T(s))=s,\quad s>a_T .}                      \tag{6}
$$

In particular $Q_T$ has a unique interior zero at $P_T(0)$.
This proves interiority for the exact all-word finite-alphabet
construction. A reduced infinite-alphabet model without (3) can
still have a boundary phase. A proven small interval of convergence
of a **particular expansion** need not contain the zero just because
the full trace exists there.

## Only one scalar thermal expansion is needed

Now take $T\downarrow0$ after the pressure limits. Let
$P_0(\mu)$ be minus the physical ground-energy density at marker
potential $\mu$, and $a_0$ the analogous empty value. For any finite
alphabet,

$$
 0\le P_T(\mu)-P_0(\mu)\le T\log d
$$

uniformly in $\mu$, by dimension counting. The analogous bound holds
for $a_T$. Fix a potential $\mu_0$ and put $s_0=P_0(\mu_0)$.
Assume $s_0>a_0$ and differentiability of $P_0$ at $\mu_0$, with
$m_0=P_0'(\mu_0)>0$. The first condition already forces a strictly
positive left slope by convexity and the limit at $-\infty$.
Suppose a calculation at **just $s_0$** gives

$$
 Q_T(s_0)+\mu_0=A T^2+o(T^2).
$$

Then the physical pressure obeys

$$
 \boxed{P_T(\mu_0)=s_0+m_0 A T^2+o(T^2).}                   \tag{7}
$$

Indeed $s_0>a_T$ at small $T$. Write $x_T=Q_T(s_0)+\mu_0$.
Equation (6) gives $P_T(\mu_0-x_T)=s_0$. The secant of $P_T$ from
$\mu_0-x_T$ to $\mu_0$ tends to $m_0$ when $x_T\ne0$.
For each fixed $h>0$ average slopes on the neighboring intervals
$[\mu_0-h,\mu_0-h/2]$ and $[\mu_0+h/2,\mu_0+h]$ bound this secant
for small enough $T$. Pass first to the ground pressures on those
fixed intervals and then send $h\downarrow0$. When $x_T=0$ the
identity is exact. This proves (7), and in fact works with any
$x_T=o(1)$ in place of the quadratic expansion. The marker density
$m_0$ is the inverse mean cell length. Since finite convex functions
of one real variable have at most countably many corners,
differentiability is automatic away from at most countably many
potentials, though it still needs verification at a specified point.

This single-tilt result uses the physical ground pressure to control
the slope. It removes the need for a uniform **thermal coefficient**
in a neighborhood. It does not calculate $A$ or establish the ground
density for a particular choice of the wrapper parameters.
