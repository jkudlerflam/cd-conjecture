# Local active-bond response below the fast scale

**[Proved.]** In the [physical qubit chain](README.md) take
translation-invariant thermodynamic energy minimizers,
$p=|g|\downarrow0$, $\lambda=\log(1/p)$,
$h/(p^2\lambda)\to t\in\mathbb R$,
$\epsilon=\operatorname{sgn}(g)$, $s_0=2/\pi$.
Use the even extension and the bulk Majorana dynamics
of [the active theorem](DYNAMICS.md). Write $G$ for
the generator in the state representation, with
$G\Omega=0$ and $[G,O]=[H,O]$. Let
$$
       P={\bf1}_{[0,p/\lambda]}(G),\quad
       D_*=D_{\lfloor1/p\rfloor},\quad d=d_*(t),\quad
       \Sigma=D_*/d,\quad z_*=2d/\pi .
$$
Use absolute staggered signs in all averages.
For every fixed site $j$ and every fixed local
polynomial $C$ in the slow Majoranas $x_i$,
$$
 \left\|P\left(\frac{A_j+s_0}{p\lambda}C+
                 \epsilon(-1)^j z_* C\Sigma\right)\Omega
                                           \right\|\to0 .         \tag{57a}
$$
This gives a local physical observable, for example
$$
        \langle(A_j+s_0) B_j\rangle
                   =-\frac{2d^2}\pi g\log(1/p)+o(p\lambda).       \tag{57b}
$$
Indeed $\langle B_j D_*\rangle\to(-1)^j d^2$.
To see this directly, approximate $D_*$ in vector
norm by a long fixed staggered block, taking $p\to0$
first and then the fixed length to infinity. This
follows from (48) by the cross-product argument
of (57) and from the local references (42).
In each of the two references the long block has
mean $\pm d$ with vanishing variance. Averaging
cancels the uniform component of the bond.

## Positivity on the full Majorana algebra

The ground generator is nonnegative, including on
vectors from odd local insertions. Here is a density
argument so one need not assume an odd-sector gap
or even impose a choice of parity on finite rings.
For any parity-homogeneous local $O$ consider the
unital channel with Kraus operators
$(I-\eta O^\dagger O)^{1/2}$ and $\sqrt\eta O$.
It fixes disjoint even operators. On all bonds
touching the support its first-order change in total
energy is $\eta\langle O^\dagger[H,O]\rangle$
by stationarity applied to $O^\dagger O$. If the
coefficient were negative, repeat the channel on
separated intervals inside a large open chain.
Each bond meets at most one interval. Affected
terms stay even and the intervals may be separated
by at least two extra sites so other channels fix
them. The resulting state on the finite Majorana
algebra is a physical spin state by the finite
Jordan–Wigner representation. A negative coefficient
would lower the thermodynamic minimum by a fixed
density at sufficiently small fixed $\eta$.
This proves nonnegativity on the local vectors,
also on their sums by parity.

For clarity these vectors form a generator core.
They span a dense invariant domain for the
generator, analytic by the nested-commutator
estimate of [the dynamics proof](DYNAMICS.md#dynamics-and-signs).
If a vector is orthogonal to the range on this
domain of $G\pm i$, each matrix element against
the unitary orbit of a local vector has Taylor
series equal to its initial value times $\exp(\pm a)$
for real time $a$, with sign fixed by that range.
Real analyticity along the orbit gives the identity
on the whole line. Boundedness forces zero. Thus
both ranges are dense, giving the core assertion
by the graph norm identity for $G\pm i$.
Consequently $G\ge0$.

## An imaginary-time cutoff

Write $H=H_a+pJ$ with $H_a=\sum A_j$ and
$J=\sum_j[\epsilon(A_j+s_0)+h/p]B_j$. Split
$y_j=a_j+a_j^\dagger$ into its uniform annihilation
and creation parts. For $u\ge0$ let
$$
 a_j(u)=\sqrt{2/L}\sum_{0<k<\pi}e^{ikj-4u\sin k}c_k
$$
in the infinite-volume Fourier convention, meaning
the $\ell^2$ packet with this continuum multiplier.
Write $a_j=a_j(0)$. These obey
$$
 [H_a,a_j(u)]=\partial_u a_j(u),\qquad
 \|a_j(u)\|+\|[J,a_j(u)]\|\le C(1+u)^{-1/2}.
$$
The first norm follows by Parseval and the two
simple endpoints. The second follows by the
disjoint-odd-term bound of [the active correction](DYNAMICS.md#removing-transitions-to-high-momenta).
The same bounds on truncated differences justify
all commutators by approximation with finite
packets, including their generator domains.

For $T=1/p$, uniformly on $0\le u\le T$,
$$
                       \|a_j(u)P\|\le C\sqrt p.                  \tag{58}
$$
Differentiate
$e^{-vG}a_j(u+v)e^{vG}P$ for $0\le v\le T-u$.
The derivative equals
$-p e^{-vG}[J,a_j(u+v)]e^{vG}P$. The first
exponential is contractive by positivity and
$\|e^{vG}P\|\le e^{1/\lambda}$. The terminal
norm is $O(\sqrt p)$ and the integral of the
derivative has that same bound.

## The logarithmic contraction

Put $D(u)=-i a_j(u)a_{j+1}(u)$, only in this
subsection. In the uniform normal ordering of
$A_j+s_0$ the scalar cancels, leaving $D(0)$,
its adjoint and the normal terms. Between $P$'s
with a fixed slow factor $C$ the latter cost
$O_C(p)$ by (58), since slow factors graded
commute with every active field. One can take
$C$ homogeneous and use linearity.

Integrate the identity
$$
             C\partial_u D(u)=[H,CD(u)]-p[J,CD(u)]
$$
between two copies of $P$. The terminal value
is $O_C(p)$, and the integral of the first term
on the right is at most
$O_C((p/\lambda)\log(1+T))=O_C(p)$. Thus
$$
       PC D(0)P=p\int_0^T P[J,CD(u)]P\,du+O_C(p).
$$
The portion with $[J,C]$ is bounded in the
integrand by $O_C(\sqrt p/\sqrt{1+u})$ by (58).
The same holds when $[J,a_j(u)]$ occurs to the
left of the other annihilator. For the remaining
term move the left annihilator through
$[J,a_{j+1}(u)]$ by anticommutation. The reordered
product has the same bound. All these errors
integrate to $O_C(p)$ with the prefactor.

Define
$$
 q_l(u)=\frac1\pi\int_0^\pi e^{ikl-4u\sin k}\,dk,\qquad
 b_l(u)=q_l(u)^2-q_{l-1}(u)q_{l+1}(u).
$$
The first is $\{a_j(u),y_{j-l}\}$. The second
is real and even, since $q_{-l}=\overline{q_l}$
and $q_l=(-1)^l\overline{q_l}$.
Using $A_k=-i y_k y_{k+1}$, the surviving
$-i\{a_j(u),[J,a_{j+1}(u)]\}$ is exactly
$-\epsilon\sum_l b_l(u)B_{j-l}$. Set
$$
         L_j=\sum_l B_{j-l}\frac1\lambda\int_0^T b_l(u)\,du.
$$
The series is absolutely convergent since
$\sum_l |b_l(u)|\le C/(1+u)$ by Parseval.
Each individual coefficient is $O(1/\lambda)$
since $|q_l(u)|\le C/(1+u)$. Therefore
$\|[L_j,C]\|=O_C(1/\lambda)$ by locality.
Taking the adjoint version with $C^\dagger$
and adding both parts proves the operator estimate
$$
       P(A_j+s_0)C P=-2g\lambda\,P C L_j P+O_C(p).               \tag{59}
$$
Commuting the slow factor past the convolution
here costs only the stated error. No factorization
between the active and slow states is used.

## Identifying the slow observable

The multiplier $l_p(q)$ of $L_j$ is uniformly
bounded, with $l_p(\pi)\to1/\pi$ and
$l_p(q)\to0$ uniformly away from $\pi$.
Indeed for $0\le q\le2\pi$,
$$
 \sum_l b_l(u)e^{-iql}
      =\frac2\pi\int_{\substack{0\le k\le\pi\\0\le q-k\le\pi}}
        (1-\cos(2k-q)) e^{-4u(\sin k+\sin(q-k))}\,dk .
$$
This follows by Fourier convolution and symmetry
in the two integration momenta. At $q=\pi$
the right side is asymptotic to $1/(\pi u)$
as $u\to\infty$, by rescaling about the two
endpoints using $\sin k\ge2k/\pi$ on the first
half and reflection. Integrate and divide by
$\lambda$. Away from $\pi$ the integral in $u$
is uniformly bounded. Near $q=0$ the numerator
is $O(q^2)$ and the sum of sines is bounded below
by a constant times $q$. Reflection covers $2\pi$.
On compact sets excluding the three special momenta
the sum of sines has a positive minimum.
Finally the right side is uniformly Lipschitz in
$q$ for all $u$. Moving the endpoints costs a
bounded amount per unit distance and differentiating
the integrand costs at most a constant times
$(1+u)\int_0^\pi e^{-4u\sin k}dk=O(1)$.
Thus $l_p(\pi+v)\to1/\pi$ uniformly for $|v|\le cp$
at every fixed $c$.

The spectral measure of the slow bonds has mass
tending to $d^2$ in this arc by (48), and the
remaining mass within any small fixed neighbourhood
of $\pi$ vanishes as that neighbourhood shrinks,
by (42)–(43). These statements apply directly to
the infinite translation spectral measure by using
continuous cutoffs between nested arcs. The multiplier
of $D_*$ differs from one by $O(c)$ on the arc
and vanishes uniformly off fixed neighbourhoods.
For fixed $j$ the shift factor on the arc tends to
$(-1)^j$. It follows by integrating the squared
multiplier difference and then sending $c\downarrow0$
that
$$
             \|(L_j-(-1)^j D_*/\pi)\Omega\|\to0 .
$$
Applying (59) to $\Omega$ proves (57a).

Codex GPT-6, 2026-12-19. Analytic derivation.
No independent review.
