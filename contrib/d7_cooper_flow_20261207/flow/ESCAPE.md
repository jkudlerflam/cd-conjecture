# Pole time and limiting channel of the leading one-loop ODE

**[Proved, independently checked.]** For every initial state in the physical vertex enclosures, the finite forward-time singularity is in the 2–4 transfer direction. One combination of the relative phases is selected at the first perturbative crossover. The statement applies to the one-loop equations of the five linearized pockets with the specified bare vertex. [Physical input](../vertices/forward.json) · [Equations and shell convention](README.md) · [Validated trajectory](escape.json)

Throughout this note $d_i=F_{ii}/h$, $b_{ij}=F_{ij}/h$, and $p_{ij}=P_{ij}/h$ for unordered edges $i<j$. The time is $s=h\ell$ with $h=10^{11}g^2$. Write $\rho_{ij}=4v_iv_j/(v_i+v_j)^2$ and $\rho=\rho_{24}$. All speeds are positive.

## Finite time from a cubic

Use the cubic and metric

$$
 U=\tfrac12\sum_{i<j}(2b_{ij}-d_i-d_j)p_{ij}^2
 -\sum_{i<j<k}p_{ij}p_{jk}p_{ik},\qquad
 R^2=\tfrac12\sum_i d_i^2+\sum_{i<j} b_{ij}^2/\rho_{ij}
        +\sum_{i<j}p_{ij}^2 .
$$

Let $G$ be diagonal with entries $2,\rho_{ij},1$ in the three sets of coordinates. The reduced beta obeys $dx/ds=G\nabla U$. Euler's identity gives $(R^2)'=6U$, and $U'=\|x'\|^2_{G^{-1}}$. Cauchy–Schwarz with $\langle x,x'\rangle_{G^{-1}}=3U$ then gives $(U/R^3)'\ge0$. If $U(s_0)>0$, integration of $R'\ge 3[U(s_0)/R(s_0)^3]R^2$ bounds the remaining lifetime by $R(s_0)^2/[3U(s_0)]$. The physical input has negative $U(0)$ but the validated flow has

$$
 U(1/4)\in[1.60486040135,\,1.60486040141].
$$

This already proves escape. Combining existence through a later step with the tightest recorded cubic upper bound gives

$$
 \frac{10404841}{16777216}<s_*
 \le \frac{39691318886512793}{64000000000000000}.
$$

The lower endpoint is a regular trajectory time. The upper endpoint uses the cubic evaluated at $s=1300605/2097152$. Both inequalities are uniform over the certified inputs. [Exact rational records](escape.json)

## Validated integration

The program reads decimal intervals for the physical forward, pair and velocity inputs. It rescales speeds by $10^{16}$ and vertices by $10^5$ before forming the dimensionless coefficients. Machin's identity with terminating alternating-series bounds encloses $\pi$ and integer square roots enclose the normalizing geometric means. All subsequent intervals use outward-rounded integer endpoints in units $2^{-100}$. Parameters $\rho_{ij}$ stay enclosed in their input intervals at every step.

Write the quadratic beta as $B(x,x)$ with $B$ bilinear. The normalized derivatives $a_m=x^{(m)}/m!$ satisfy

$$
 a_0=x,\qquad (m+1)a_{m+1}=\sum_{k=0}^{m} B(a_k,a_{m-k}).
$$

For a start box $I$, each step of length $t$ explicitly verifies $\sup_{x\in Y}\|B(x,x)\|_\infty<r/t$ on $Y=I+[-r,r]^{25}$. Continuity, local existence and the strict inequality keep the solution inside $Y$ through the step. The interval Taylor polynomial evaluates $a_0,\ldots,a_5$ on $I$ and encloses the order-six remainder as $t^6a_6(Y)$. The program reduces the step with the maximum absolute coordinate, allowing independent outward rounding at each operation. The 1,803 steps run from $1/512$ down to $2^{-34}$. The largest initial coordinate width is below $9.0\times10^{-18}$. [Verifier](certify_escape.py) · [Coordinates reconstructed independently](../auditor/cone_audit.py)

## An invariant region selects one pair

Set $p=p_{24}$ and use $d\tau=p\,ds$ once $p>0$. Put

$$
 a=-d_2/p,\qquad b=-d_4/p,\qquad c=b_{24}/p,\qquad u_{ij}=p_{ij}/p .
$$

Then $u_{24}=1$. Let $M=\max_{ij\ne24}|u_{ij}|$, and let $Z$ be the largest absolute density ratio excluding $d_2/p,d_4/p,b_{24}/p$. The region is $0.45\le a,b,c\le0.55$, $M\le0.05$, $Z\le0.025$. On the actual input at $s=79/128$, the interval integrator gives $167.2112400<p<167.2112419$ and

| Quantity | Outward bounds at entry |
|---|---|
| $a$ | $(0.4945533657,\ 0.4945533765)$ |
| $b$ | $(0.4937191430,\ 0.4937191538)$ |
| $c$ | $(0.5055371009,\ 0.5055371119)$ |
| $M$ | $<0.033982$ |
| $Z$ | $<0.009781$ |

The velocity factor is $0.99859326429\le\rho\le0.99859326430$. Inside the region

$$
 r=\frac{dp/ds}{p^2}=a+b+2c-\sum_{k\ne2,4}u_{2k}u_{4k},
 \qquad 1.7925\le r\le 2.2075 .
$$

Primes in the remaining proof denote $\tau$ derivatives. The three distinguished density ratios satisfy

$$
 a'=1+\sum_{k\ne2,4}u_{2k}^2-ra,\quad
 b'=1+\sum_{k\ne2,4}u_{4k}^2-rb,\quad c'=\rho-rc .
$$

At $a=0.45$ one has $r\le2.1075$ and $a'>0$. At $a=0.55$ one has $r\ge1.8925$ and $a'\le1.0075-0.55(1.8925)<0$. The bounds for $b$ are identical. At $c=0.45$ one has $r\le2.0075$, and at $c=0.55$ one has $r\ge1.9925$. The certified $\rho$ gives $c'>0$ and $c'<0$, respectively. Each other density ratio $z$ has $z'=-rz+q$ with $|q|\le4M^2\le0.01$. Both walls $z=\pm0.025$ point strictly inward.

For an edge joining one distinguished channel ($2$ or $4$) to a spectator, its pair equation contains the other distinguished-channel transfer to the same spectator with unit multiplier. The other two triangular products each have magnitude at most $M^2$. At a maximizing edge the upper derivative of its absolute ratio is thus at most

$$
 [\,0.55+0.025+2(0.025)+1+2M-r\,]M\ \le -0.0675M .
$$

For a pair of spectators the bound is $[4(0.025)+3M-r]M$, which is smaller. The same inequality holds for the upper right derivative of the finite maximum $M$. This proves invariance on every face and $M(\tau)\le M_0 e^{-0.0675(\tau-\tau_0)}$.

Since $dp/ds=rp^2$ and $r$ stays bounded above and below by positive constants, $p$ diverges in finite $s$ and $\tau\to\infty$ there. The other density ratios tend to zero by the forced equation for $z$. Also $(a-b)'=-r(a-b)+O(M^2)$ and $(c-\rho a)'=-r(c-\rho a)+O(M^2)$. Consequently $a'=1-2(1+\rho)a^2+o(1)$. Positivity and boundedness of $a$, together with the strict sign away from the unique positive equilibrium, give

$$
 r\to\sqrt{2(1+\rho)},\qquad
 a,b\to[2(1+\rho)]^{-1/2},\qquad c\to\rho[2(1+\rho)]^{-1/2}.
$$

In particular $p\sim\{(s_*-s)\sqrt{2(1+\rho)}\}^{-1}$. Because $(\log p)'=r\le2.2075$, the other-pair ratio obeys $M\le M_0(p/p_0)^{-27/883}$. Thus at any fixed small physical 2–4 threshold $P_{24}=\varepsilon$, all other physical pair couplings vanish relative to $\varepsilon$ as $h\to0$ in the one-loop system.

The interval entry and strict inward inequalities persist under sufficiently small changes in the initial dimensionless point and velocities. No coefficient was tuned in constructing the trajectory. Extending the perturbative conclusion to fixed finite microscopic parameters requires the separate band, sector and density matching. [Independent cone calculation](../auditor/cone_audit.py)
