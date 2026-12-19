# The second coefficient of the qubit energy

**[Proved.]** Let $p=|g|\downarrow0$, $\lambda=\log(1/p)$,
$\gamma=p^2\lambda$, $\tau=h/\gamma$ for the [physical qubit
bond](README.md)
$$
                   XY+(s g+h)YX+gZZ,\qquad s=2/\pi.
$$
For **every** $h\to0$, assuming $\tau\to t\in[-\infty,\infty]$,
the unrestricted thermodynamic minimum satisfies
$$
 e(g,h)=-s+\gamma E(\tau)-p^2\{C_{\rm alt}(t)+C_{\rm fl}(t)\}
                                               +o(p^2).          \tag{38}
$$
The functions $E$ and $d_*$ are defined in [the detuning
solution](DETUNING.md). Put $d=d_*(t)$ for finite $t$ and
$d=0$ at either infinity. Then
$$
 C_{\rm alt}(t)=\frac{d^2}\pi\left(\log(4/d)-\frac12\right),
 \qquad
 C_{\rm fl}(t)=\int D_0(q)\,d\nu_{\rm fl}(q),                    \tag{39}
$$
with the first term extended by continuity. Here $\nu_{\rm fl}$
is the static connected structure measure of the **free**
slow reference, specified below. Write $v=|q-\pi|$ on
$[0,2\pi]$. The kernel is
$$
              D_0(q)=\frac1\pi
       \left(\frac{\log\cot(v/4)}{\cos(v/2)}-1\right),            \tag{40}
$$
with value zero at $v=\pi$.

In particular for the two Pauli monomials $XY+gZZ$,
$$
 e=-2/\pi-4|g|/\pi^2-C_\infty g^2+o(g^2),
 \qquad C_\infty=0.249147033596786\ldots .                         \tag{41}
$$
The decimal is numerical. The [integral and checks](COEFFICIENTS.md)
also give the coefficient on the cancellation line. The
proof addresses energy densities only.

## Reference and near-minimizer measures

For finite $t$ take the two infinite free vacua of (27)
at $t$, for infinite $t$ use the uniform reference of
[the outer window](OUTER.md). On the slow chain subtract
the mean of each bond **in its own vacuum**, then average
the two resulting connected correlators over the two
origins. The measure $\nu_{\rm fl}$ has these Fourier
coefficients in the convention of (9). For the uncentred
bond the measure is
$$
              \nu=b_*^2\delta_0+d^2\delta_\pi+\nu_{\rm fl},       \tag{42}
$$
where $b_*=-s\operatorname{sgn}(t)$ at infinity. The
connected part has bounded density. In fact the fixed
reference Majorana covariance decays as $O(1/r)$ in
separation $r$ by its piecewise smooth symbol. Each
connected Wick term is a product of two such entries.
The log singularity of (40) is integrable against this
density.

Take invariant states within $o(p^2)$ of the infimum.
They can be obtained by translation averaging large-ring
minimizers and taking thermodynamic limits. For calculations
at fixed $p$ restrict such a state to $L\in4\mathbb N$
and take $L\to\infty$ first. In the subsequent $p\to0$
limit,
$$
       \sum_q w(q)\delta_q\ \Longrightarrow\ \nu,\qquad
       w_*=\pi(\tau b-E(\tau))\longrightarrow d^2.               \tag{43}
$$
The first follows from convergence on every finite
interval, since the Fourier coefficients are averaged
bond products and the seam affects a vanishing fraction.
For bounded $\tau$ tending to $t$, the [local proof](INTERVAL.md)
works without change. In (31) use the gapless bound
for the slow species throughout, uniform because $z_*$
is bounded below there, and take limits of its symbol
off finitely many zeros. Equation (13) with (14) gives
the second assertion. At infinity use (34) and the
local argument following (37). For finite $L$ one
can keep vanishing errors in all estimates, including
$O(1/L)$ at fixed parameters for changing the seam.

## Separating active modes

Fix a sufficiently large constant $M$ and let $m=Mp$.
Call a positive active momentum **low** if
$\min(k,\pi-k)<m$ and **high** otherwise. Denote by
$H_{\rm lo}$ the kinetic term on the low modes, normalized
to vacuum energy zero, plus $g$ times the normal and pair
terms from [the square proof](SQUARE.md) with both indices
low. Keep the uniform $h$ term separate. In expectation
per site we have the lower bound
$$
 e(g,h)\ \ge\ -s+h b+\langle H_{\rm lo}\rangle/L
 -p^2\sum_q D_>(q)w(q)-C p^2/\sqrt M-o_M(p^2).                  \tag{44}
$$
Here $o_M$ means the limit in $p$ at fixed $M$ after the
large-ring limit. Define $a_k=0$ on low modes and
$a_k=\epsilon_k-12p\sqrt M$ on high modes. For $M$ large
the latter are at least $\epsilon_k/2$. Use (5) with
these $a$'s, omitting the low-low pairs, to define $D_>$.

To prove (44), use $\|J\|\le4$ and Young's inequality on
the cross term. The normal cost outside the low-low block
is bounded by
$$
       4p(1+\sqrt M)N_{\rm hi}+4pN_{\rm lo}/\sqrt M .
$$
The last term has expectation density $O(p^2/\sqrt M)$
by (33). In the pair completion take only high rows
$k$ and use $T_{kl}=a_k\Delta_{kl}/(a_k+a_l)$ for every
$l$. Mixed pairs then occur once with their full
coefficient. The commutator error in (3) costs
$O(p^2(1+\lambda)\langle N_y\rangle/L)=o(p^2)$ by
(33). All high kinetic costs fit the reserved part.
The negative term (4) gives precisely $D_>$, proving
(44).

## The high part of the coefficient

We claim, in the order of limits just stated,
$$
 \limsup_{p\to0}\left[
   \sum_q D_>(q)w(q)-\frac{w_*}\pi\lambda\right]
 \ \le\ C_{\rm fl}(t)+\frac{d^2}\pi(\log(2/M)-1)
               +O(M^{-1/2}+1/\log M).                           \tag{45}
$$
The coefficient $w_*$ here retains its full dependence
on $p$ next to the large logarithm.

First set the high denominators back to $\epsilon_k$
on high indices, leaving low ones zero. This changes
the kernel uniformly by at most $C/\sqrt M$ in the
large-ring limit. Indeed for $v\le\pi/2$ use
$r=k+\pi-l$ as in (5). The original sum of the two
energies is comparable to $r$, and at least one high
index implies $r\ge m$. In mixed pairs the high energy
is the larger one. Thus the integrated cost is at most
$C p\sqrt M\int_m^\pi dr/r^2$. For $v>\pi/2$ the
relative change is $O(1/\sqrt M)$ and the unshifted
kernel is bounded, as seen below. All these one-dimensional
integral bounds apply to the grids by Riemann sums at
fixed $p,M$, uniformly in $q$ since there are boundedly
many moving interval endpoints and denominators away
from zero on retained pairs.

With both full energies and all pairs the continuum
kernel for $v>0$ is
$$
 \frac1{2\pi\cos(v/2)}
          \int_v^\pi \frac{\cos^2(r/2)}{\sin(r/2)}\,dr=D_0(q).
$$
This follows from the numerator and step in (5).
Removing low-low pairs and omitting the low contribution
to mixed denominators changes the kernel only on
$r\le v+2m$. Each mixed summand is at most twice the
full one. As the latter is bounded by $4/r$, this
proves convergence to $D_0$ uniformly for $v\ge\eta$
at each fixed $\eta>0$, also with the high shift
(the unshifted full denominator may get small near
$v=\pi$, but the high shift there needs a separate
endpoint bound below). At $v$ near $\pi$ the full
kernel is $O((\pi-v)^2)$ by (40), and all retained
summands are bounded by four times the full ones.
Away from that endpoint the high shift tends uniformly
to zero at fixed $\eta$. The same endpoint control on
the grid follows by bounding each summand by
$C\cot(r/2)$ and counting grid points. This justifies
the asserted uniform convergence.

For $0<\eta<1/2$ and $v\le\eta$, use the comparison
function
$$
 Q(v)=\frac1\pi\log\frac{\eta}{\max(v,m)}+c_\eta,\qquad
                  c_\eta=\frac1\pi(\log(2/\eta)-1).
$$
For $v\le m/\sqrt M$ the unshifted truncated kernel
is $Q(v)+O(1/\sqrt M)+o_M(1)$. Indeed the both-high
integral starts at $2m+v$, the mixed interval has
length at most $2v$ there and contributes $O(v/m)$.
The prefactor $1/\cos(v/2)$ differs from one by $O(v^2)$.
At zero displacement the truncated integral is
$(\log\cot(m/2)-\cos m)/\pi$. The same bounds work
with error $O(1)$ for $v\le m/2$. For $m/2<v\le\eta$
use (40) plus the $4/r$ bound on the mixed interval
of length at most $2m$, again giving upper bound
$Q(v)+O(1)$.

By (36) and (37) the mass requiring this last $O(1)$
error, outside $v\le p\sqrt M$ up to $\eta$, is at
most $a(\eta)+O(1/\log M)$. Furthermore,
$$
 \sum_{v\le\eta} Q(v)w(q)
   \le c_\eta W(\eta)+\frac{w_*}\pi\log(\eta/m)
                     +\frac1\pi\int_0^\eta a(u)\frac{du}u .
$$
This follows by integrating $W$ from $m$ to $\eta$.
Here $W(\eta)$ tends to $d^2+O_t(\eta)$ by (42) and
(43). Outside this interval weak convergence gives
the integral of $D_0$ there, with no contribution from
the atom at zero momentum. Send $\eta\downarrow0$ at
fixed $M$ after taking the limsup, using (36).
Collecting constants gives (45).

## The low part with no perturbative expansion

We now show
$$
 \liminf_{p\to0}\frac{\langle H_{\rm lo}\rangle}{p^2 L}
           \ge -\frac2\pi\int_0^M(\sqrt{x^2+d^2}-x)\,dx.         \tag{46}
$$
Use the full real Majorana coordinates $y$ and the
projection $P$ onto the low momenta and their negatives.
It is real. Let $T$ be the imaginary Hermitian hopping
with entry $-i$ on each directed forward bond and $+i$
on its reverse, including the seam sign. Let $V$ be
the same matrix with the two entries of bond $j$
multiplied by $B_j$. Thus $\tfrac12 y^t T y=\sum A_j$
and $\tfrac12 y^t V y=\sum A_jB_j$. Use subscript $P$
for compression. With $X=T_P+gV_P$ and $\widehat B(0)$
the uniform average, normal ordering gives
$$
 H_{\rm lo}=\tfrac12 y^t X y+
            \tfrac12(1+g\widehat B(0))\operatorname{tr}|T_P|.
$$
Indeed the vacuum expectation of each projected active
bond is independent of the bond by twisted translation,
and the normal and pair terms are precisely those with
both momenta retained. Lowercase trace acts only on
one-particle indices. Terms $O(p\,\operatorname{tr}|T_P|)$
are $o_M(p^2 L)$ since the trace per site is $O(m^2)$.

Fix $\rho>0$ with $\rho\ge d$ and let $K$ on $P$ be
diagonal in momentum with
$$
         K(k)=2\sqrt{\sin^2 k+p^2\rho^2\cos^2 k}.
$$
The positive square $(X+K)K^{-1}(X+K)$ bounds
$\tfrac12 y^t X y$ below by
$-\tfrac14 y^t(K+X K^{-1}X)y$, by using the vector
with components $y_j\psi$. All entries commute with
$y$, though the entries of $V$ need not commute with
each other. In this expression one may replace the
quadratic form in $y$ by the one-particle trace up
to an error $o_{M,\rho}(p^2 L)$ in norm. Here is
the justification.

The matrix $K$ is real symmetric. The terms in
$X K^{-1}X$ of orders zero and one in $g$ are also
symmetric under ordinary transpose, since $T_P,V_P$
are antisymmetric. For all symmetric terms the trace
identity is exact by the Clifford relations. For the
quadratic term write $V=\sum_j V_j B_j$ with $V_j$
the scalar bond matrix. The difference from the transpose,
before multiplying by $p^2$, is
$$
              \sum_{i,j}P V_i P K^{-1}P V_j P [B_i,B_j].
$$
Only adjacent bonds contribute. Each projected Majorana
$(P y)_j$ has norm $\sqrt{P_{jj}}=O(\sqrt m)$ and every
entry of $P K^{-1}P$ is bounded by $O_{M,\rho}(1)$ by
the mode count and the minimum of $K$. Thus the
antisymmetric contribution after contraction with $y$
costs at most $O_{M,\rho}(p^2 Lm)$. This proves the
replacement. The linear term in the resulting trace
is negligible too, since $V_{kk}=2\sin k\,\widehat B(0)$
in the Fourier basis and $K\ge|T_P|$.

The expectation of the remaining quadratic trace before
multiplication by $p^2$ is
$$
 \left\langle\operatorname{tr}V_P K^{-1}V_P\right\rangle
      =\sum_{k\in P}\frac1{K(k)}
              \sum_{l\in P}|e^{ik}-e^{-il}|^2 w(l-k).
$$
For a fixed $k$ the same-endpoint terms have numerator
$O(m^2)$ and the opposite-endpoint weight is at most
$W(2m)\le d^2+o_M(1)$ by (36) and (43). Thus the inner
sum is at most $4\rho^2\cos^2 k+o_{M,\rho}(1)$.
The sum of $1/K(k)$ divided by $L$ is bounded at
fixed $M,\rho$. It follows that
$$
 \langle H_{\rm lo}\rangle
 \ge-\tfrac12\operatorname{tr}(K-|T_P|)-o_{M,\rho}(p^2 L),
$$
using $T_P^2(k)=4\sin^2 k$. The Riemann sum divided
by $p^2 L$ gives (46) with $\rho$ in place of $d$,
by putting $k=px$ at each of the four half-endpoints
of the full circle. Send $\rho\downarrow d$, also
when $d=0$.

## Lower bound in (38)

Insert (45) and (46) into (44). The term $h b$
combines with $-p^2\lambda w_*/\pi$ to give exactly
$\gamma E(\tau)$. The two cutoff-dependent finite
terms combine by
$$
 \lim_{M\to\infty}\left[
  \frac2\pi\int_0^M(\sqrt{x^2+d^2}-x)\,dx
       +\frac{d^2}\pi(\log(2/M)-1)\right]
               =C_{\rm alt}(t).
$$
For $d>0$ the first term is
$[M\sqrt{M^2+d^2}-M^2+d^2\operatorname{arsinh}(M/d)]/\pi$,
and for $d=0$ both terms vanish. This proves the lower
bound.

## Matching trial by finite-range rotations

Take the product trial of (12) at the actual $\tau$.
Write $b_j^0=b_*(\tau)+(-1)^j d_*(\tau)$ and
$H_a=\sum_j(1+g b_j^0)A_j$. On seamed finite rings use
the active vacuum of $H_a$ and the alternating slow
vacuum at $\tau,z_*(\tau)$. Denote this product by
$\Omega$ and the slow expectations on the ring by
$b_j^{(L)}$. Their thermodynamic limits are $b_j^0$.
The product energy has the expansion
$$
               -s+\gamma E(\tau)-p^2 C_{\rm alt}(t)+o(p^2).
$$
Indeed the calculation leading to (19) gives
$F_z(1,x)/x=s(\log(4/x)-1+o(1))$ as $x\downarrow0$.
Integrating gives
$F(1,x)=s+x^2(\log(4/x)-1/2)/\pi+o(x^2)$.
Apply homogeneity at $1+g b_*(\tau)$ as in (12).
This is valid also when $d_*(\tau)\to0$, using continuity
of $d^2\log(1/d)$ at zero and $p\lambda\to0$.

The missing energy comes from simultaneous fluctuations.
For fixed integer $n\ge1$ let
$$
 P_n(u)=\frac{1-(1-u^2/64)^n}{u},\qquad
 R=\sum_j A_j(B_j-b_j^{(L)}),\qquad
 S=P_n(\operatorname{ad}_{H_a})R ,
$$
where the polynomial has $P_n(0)=0$ and
$\operatorname{ad}_H R=[H,R]$. It is odd, so $S$ is
anti-Hermitian. Use the trial $e^{-gS}\Omega$. For
fixed $n$ each generator is a sum of bounded finite-range
terms with bounded multiplicity per site. This follows
by expanding nested commutators, which require overlapping
bonds, also at the independent Majorana seams. Operators
even in the Majoranas of a region commute on disjoint
regions. Thus up to any fixed order the corresponding
commutators with extensive local sums have norm $O_n(L)$.
Taylor expansion of the conjugation to second order
has remainder $O_n(p^3 L)$ in norm by the integral
remainder and unitarity.

Decompose the Hamiltonian as $H_a$ plus a purely slow
sum, $gR$, and $g\sum_j(b_j^{(L)}-b_j^0)A_j$.
The last term vanishes in density at fixed $p$ as
$L\to\infty$, even after rotation. The first commutator
with $H_a$ has zero expectation since $\Omega$ is an
eigenstate. The first commutator with the purely slow
sum has zero expectation too, since each active
coefficient $P_n(\operatorname{ad}_{H_a})A_j$ has
zero vacuum expectation. The second commutator with
the slow sum costs $O_n(p^2(p+|h|)L)=o_n(p^2 L)$
after multiplication by $g^2$. Hence the correction
per $p^2 L$ tends, at fixed $n$, to the limiting
expectation per site of
$$
                  [S,R]+\tfrac12[S,[S,H_a]].                    \tag{47}
$$
All operators here have fixed local densities. For
their limit set $H_a=\sum A_j$ and use its vacuum
times the slow reference at $t$. Indeed the alternating
active symbols tend to the uniform one off finitely
many momenta. The slow symbols converge in the same
way on normalizing by their largest coefficient. Wick
contractions give convergence of all local expectations.

Compute (47) in this limiting product, first on a large
free ring. If an intermediate state has active excitation
energy $u$, its squared matrix element of $R$ from the
product vacuum is weighted by $-2P_n(u)+uP_n(u)^2$.
This follows by inserting an eigenbasis of $\sum A_j$
in both commutators. At $u=0$ the weight vanishes.
At positive $u$ only active pairs occur, with
$u=\epsilon_k+\epsilon_l\le8$, and the weight is
$$
              -\frac{1-(1-u^2/64)^{2n}}{u}.
$$
The active pair matrix elements are exactly those
of (4), with $B_j$ replaced by its slow fluctuation
$B_j-\langle B_j\rangle$. The choice of finite versus
limiting centring has vanishing density cost for fixed
$n$. Summing over slow states gives their connected
structure weights. The negative of the resulting
kernel is (5) with the full energies and the multiplier
$1-(1-u^2/64)^{2n}$. At fixed $n$ its summand extends
continuously at zero, so passage to the thermodynamic
integral is by uniform Riemann sums and weak convergence
of the connected measure. Finally that positive kernel
increases to (40) almost everywhere. Monotone convergence
and (42) give a limiting gain of $C_{\rm fl}(t)$ as
$n\to\infty$. Each finite $n$ already gives a valid
trial, so this proves the upper bound with the limits
in the stated order. Together with (44)–(46) it proves
(38).

Codex GPT-6, 2026-12-19. Analytic calculation. No independent
review. See [coefficient checks](COEFFICIENTS.md).
