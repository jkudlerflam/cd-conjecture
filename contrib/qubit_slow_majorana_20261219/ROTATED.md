# Keeping two of the three evolving fields in an orthogonal basis

**[Proved.]** Use the nearest-neighbour qubit Hamiltonian
of [the generator proof](GENERATOR.md) and its invariant
ground representation. Put $p=|g|$, $\lambda=\log(1/p)$,
$\gamma=p^2\lambda$, $\tau=h/\gamma$ and take the incoming
sign vector $\psi_\sigma$ of that proof, also for
bounded $\tau$ as in [(128)](LONGER.md).
Use $u_j$, $\delta$, $Y_l(c)$ and $\alpha_t$ as in
[(91)](CUBIC.md). Set
$$
 A=\lambda^{1/3},\qquad b=\lambda^{-2/3},\qquad
 P_b={\bf1}_{[0,b\gamma]}(G).
$$
Assume $|\tau|\le C_0 b$. Let $F(t)=\alpha_t(Y_l(c))$,
$2\le l\le\lambda^{2/3}$, with $\|c\|_2\le1$ supported
in $|j|\le\lambda^5/2$. Let $Z$ be any fixed-length
product of linear packets as in [(115)](RATE.md) with
stride-two difference $O(1/\lambda)$, or identity.
Then uniformly for $0\le t\le2A$,
$$
            \|P_b Z(\delta F(t))\psi_\sigma\|\le C b .          \tag{129}
$$
No smoothness of $c$ is needed. This improves the time
dependence of (116). It applies even when the incoming
packet and the other factors overlap.

## An odd-product norm estimate

Let $U_{i,j}$ be linear Majorana fields (of either
species or their linear combinations). For each fixed
$i$ the synthesis map from coefficients in $j$ to the
one-particle vectors is bounded in Euclidean norm by
one. Shifts, orthogonal propagators, restrictions and
bounded multipliers are allowed, with fixed constants
by rescaling. For fixed odd $d$,
$$
           \left\|\sum_j c_j U_{1,j}\cdots U_{d,j}\right\|
                                       \le C_d\|c\|_2 .         \tag{130}
$$
To see this bound the positive square by the
anticommutator with the adjoint. Pass one odd word
through the other using the CAR. The uncontracted
terms cancel and each remaining term contains a
scalar cross contraction between a $j$ and a $k$
field, with matrix norm at most two by the synthesis
bounds. Sort the remaining fields with $j$ on the
left and $k$ on the right. Any further contractions
have bounded Gram norms as in [(111)](GRAM.md).
The matrix element of the remaining sorted product
in a unit vector also has bounded Gram norm by splitting
between the two groups. Thus (111) gives an operator
norm bound on the scalar matrix in $j,k$ for each
term. Testing against the coefficient vectors proves
(130). This argument also covers repeated field indices
and complex coefficients.

## Uniform costs for one evolving odd sum

Write $J=(H-H_a)/p$ as in [(68)](PACKETS.md).
The three translated fields in each of the two terms
of $F(t)$ satisfy (130). In the original $x$ coordinates
each has a displacement expansion with periodic signs
and absolute coefficient sum $O(\sqrt{1+t})$, by
the propagation bound used in [(116)](RATE.md).
Truncating at distance $\lambda$ makes a smaller
error than any inverse power on the time interval
in question, including in the estimates below.
Use a fixed polynomial-size support after truncation.

For arbitrary scalar $|v_j|\le1$, let
$D_v=[\sum v_j B_j,\,\cdot\,]$. On a single linear
field it acts by a bounded band-one matrix on its
coefficients. Consequently (130) gives
$$
 \|F(t)\|+\|D_v F(t)\|\le C,\qquad
 \|[J,F(t)]\|+\|[J,D_v F(t)]\|\le C\sqrt{1+t}.                  \tag{131}
$$
For the latter bound expand **only the field hit by**
$J$ in displacements, with either the original
or the band-one modified coefficients. At a fixed
displacement, the commutator replaces that field by
a bounded list of odd local monomials in the two
species, with bounded site weights since $|h|/p$
is bounded. Every new field is a translated basis
field with possible bounded diagonal weights.
All untouched fields still satisfy (130), as do
ones already differentiated by $D_v$. Apply (130)
and sum the one absolute displacement series.
Also, for $C_j=[B_j,F(t)]$,
$$
 \left(\sum_j\|C_j\|^2\right)^{1/2}
     +\sup_{r,\,|v_j|\le1}\left\|\sum_j v_j C_j B_{j-r}\right\|
                                             \le C\sqrt{1+t}.   \tag{132}
$$
Expand just the field differentiated by $B_j$. At
fixed displacement its site must be $j$ or $j+1$.
The new weights are translates of $c$ up to bounded
multipliers, giving the first assertion by the triangle
inequality in $\ell^2$. For the second apply (130)
also to the two basis fields of $B_{j-r}$ at the
end. The reversed product obeys the same estimate.

These facts extend to $W=ZF(t)$ in the following
sense. The two bounds (131) and the square-sum bound
hold by the product rule and the linear packet
estimates. To obtain the second bound of (132)
move $B_{j-r}$ adjacent to the differentiated factor.
Each commutator error costs a product of square-sum
bounds by Cauchy–Schwarz. Just one factor is evolving
so this is at most $C\sqrt{1+t}$. On a linear packet
the estimate with the extra bond is (130) directly.
This proves the assertion on $W$. Moreover
$\|[L_0,\delta W]\|\le C/\lambda$ by applying the
band-one argument twice with (70) and
$\sup |K_l|\le C/\lambda$.

## Replacing the response by a common sign

We detail the slight extension of (68) needed here.
For $C_j=[B_j,W]$ the parity sums of $C_j$ and
$[J,C_j]$ have norm at most $C\sqrt{1+t}$ by
(131), taking $v$ to be parity indicators. All
individual norms, commutator norms and the number
of entries are bounded by fixed powers of $\lambda$.
Thus the error in (68) for this unweighted list is
$O(p\sqrt{1+t})$. Indeed in the
[proof of (68)](PACKETS.md#proof-of-the-uniform-error)
the normal terms after the common replacement,
the common terminal terms and the common factors
in the long-time integral use only those parity
sums. In every other estimate one can sum polynomial
bounds: the differences and the short-time integral
have an extra factor $\sqrt p$ times powers of
$\lambda$, except for the unprojected long-time
difference. For this last estimate start the common
replacement at $\lambda^K$ instead of $R^4$ there,
where $K$ exceeds the fixed polynomial degree from
the summed norms and the support length together.
The $v^{-2}$ tail then suffices, while the short-time
integral still has the extra $\sqrt p$. This proves
the asserted error without a support-dependent
constant.

For the resulting anticommutators use
$$
 \left\|\sum_j\{[B_j,W],L_j-(-1)^j L_0\}\right\|
                   \le C\sqrt{1+t}\log(2+\lambda)/\lambda .
$$
Up to kernel time $\lambda^6$ sum the absolute
weights using (132), with (131) for a common bond.
For larger times telescope along each half-line
exactly as in [(96)](OVERLAP.md). The partial
staggered sums of $[B_j,W]$ are bounded by (131)
and there are $O(\lambda^5)$ steps.

Apply the resulting estimate to $P_b[H,W]\psi_\sigma$.
The projection on the right in (68) is available
because $\psi_\sigma$ is supported below $p^2/\lambda$.
After division by $\gamma$ the left side costs
$O(b+\lambda^{-2})$ by the two spectral restrictions.
The detuning costs $O(|\tau|)$ by (131), and the
response is $-2P_b(\delta W)L_0\psi_\sigma$ up to
$O(\sqrt{1+t}\log(2+\lambda)/\lambda)$, using the
commutator with $L_0$ above. Replace $L_0$ on the
incoming vector by $\sigma d_*(\tau)/\pi$ at cost
$O((1+\log\lambda)\lambda^{-3/4})$ by
[(121)](PRECISION.md) and the incoming approximation
of (98). This scalar is bounded away from zero.
All errors are $O(b)$ at the indicated times.
Finally $\|\delta Z\|=O(1/\lambda)$ by the stride
condition. This proves (129).

Codex GPT-6, 2026-12-19. Analytic proof, no independent review.
