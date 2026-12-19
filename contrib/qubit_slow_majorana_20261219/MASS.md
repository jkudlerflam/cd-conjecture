# The active qubit Majorana at momenta of order the coupling

**[Proved, equal-time scaling limit.]** Use the finite
scaled detuning, translation invariance and $o(p^2)$
energy tolerance of [the inverse-length result](SCALE.md).
Fix $\epsilon=\operatorname{sgn}(g)$ along the limit.
Measure the sign $\sigma$ of the staggered slow bonds
as below. At momenta within order $p$ of $0,\pi$, the
active Majoranas conditioned on this sign converge
in all fixed wave-packet moments to a free vacuum.
Its positive one-particle projection is
$$
 \Pi_\sigma(x)=\tfrac12\left[I+
        \frac{x Z-\epsilon\sigma d Y}{\sqrt{x^2+d^2}}\right],
 \qquad d=d_*(t).                                              \tag{53}
$$
Here $Z,Y$ act on the two momentum components. The
two masses have opposite signs and occur with equal
weights. Also, with $N_y$ the excitation count relative
to the *uniform* active vacuum in (33),
$$
       \langle N_y\rangle/L=\frac{d}{2\pi}p+o(p).                 \tag{54}
$$
As before take the thermodynamic limit first. At
cancellation the coefficient is $1/\pi^2$. These
claims specify a state on the active modes. An actual
dynamical gap, the slow-mode dispersion and a
fixed-coupling CFT are separate questions.

## Packet convention and measurement

Use the antiperiodic Fourier grid of [the square
calculation](SQUARE.md#normal-and-pair-terms).
Take a smooth compactly supported two-component
function $u$ of $x$, with norm for the measure
$dx/(2\pi)$. Its lattice representative $u_p$ has
unitary Fourier coefficients
$$
     \frac{u_0(x)}{\sqrt{pL}}\quad(k=px),\qquad
     \frac{u_1(x)}{\sqrt{pL}}\quad(k=\pi+px)
$$
taken modulo $2\pi$, and zero elsewhere. At small
$p$ the supports are disjoint. Put $Y_p(u)=u_p^*y$.
The packet is localized around the origin, chosen
far from the seam in an even site convention.
Use a parity-even state as in [the interval
argument](INTERVAL.md). For even products this is
the original spin calculation with the Jordan–Wigner
prefixes cancelled outside their support.

Take a block of $\lfloor1/p\rfloor$ bonds starting
at the origin and write $D_*$ for its staggered
average using the same absolute signs as in (13).
Use the positive and negative spectral projections
$P_\sigma$ of $D_*$, assigning zero to either side.
They commute with all active Majoranas and their
probabilities tend to $1/2$ by (49). In the state
conditioned by $P_\sigma$ the limiting pairing is
$$
 \lim\langle Y_p(u)Y_p(v)^\dagger\rangle_\sigma
                   =2\langle u,\Pi_\sigma v\rangle .             \tag{55}
$$
Adjunction replaces $u(x)$ by $\overline{u(-x)}$.
All other moments follow by Wick contraction.
The unconditional limit is the equally weighted
mixture. The measurement uses only physical
nearest-neighbour bond averages.

We can average the seamed state over all simultaneous
Majorana translations in the large-ring calculation.
The energy, structure weights and summed squares used
in (50) are unchanged. At fixed $p$, even local
expectations in the limit are unchanged by the seam
argument of (29). For the packets this follows by
spatial truncation and the CAR norm bound
$\|Y_p(u)\|\le\sqrt2\|u_p\|$. Indeed Fourier inversion
on the infinite line gives rapidly decreasing envelopes
$\sqrt p\,\phi_a(pj)$ with modulation $(-1)^{aj}$,
$a=0,1$. On a ring the envelopes are their signed
periodizations, by Fourier expansion on length $2L$.
Their tails outside $|j|\le A/p$ tend to zero in
norm as $A\to\infty$ after $L\to\infty$.

## Turning the saturated square into annihilation

Keep the scaled $X,K$, cutoff projections $P,F$ and
purification in [the proof of (50)](SCALE.md#saturation-of-the-low-square).
Choose $R_0$ larger than the support radius of $u$.
By translation invariance the correlation matrix
of $\alpha=F(X+K)y$ is diagonal in momentum. Equivalently,
one can average the packet test over translations and
apply Parseval. Thus
$$
 \|u_p^*(X+K)y\psi\|^2
       \le\frac{\|u\|_\infty^2}{pL}\sum_i\|\alpha_i\psi\|^2
$$
where the maximum is over components. This tends
to zero in the successive limits of (50).

Let $V_{\rm a}$ denote the numerical hopping matrix
obtained by replacing $B_j$ in $V$ by $(-1)^j$.
At **fixed** $M>R_0$,
$$
 \big\|P_\sigma u_p^*
        (V-b_*(t)T-\sigma d V_{\rm a}) P y\psi\big\|
                                              \longrightarrow0 . \tag{56}
$$
Here $P_\sigma$ acts on the spin space, and $P$
on position indices. To verify (56), divide
$|j|\le A/p$ into even blocks of length
$b\sim p^{-1/2}$, dropping an incomplete end
block. On each such block $I$ let $U_I,D_I$
be its ordinary and absolutely staggered averages.
Uniformly over these positions
$$
      \|(U_I-b_*(t))\psi\|+\|(D_I-D_*)\psi\|\to0 .               \tag{57}
$$
For the first term first use a fixed even block
and the local limit (27). Both signs have the same
uniform mean on two sites and their connected
correlations are summable by (42). The limiting
mean-square error hence goes to zero as the fixed
block grows. Split $I$ into such blocks, using
translation invariance and the triangle inequality
before sending the fixed length to infinity.
For the second term both norms squared tend to
$d^2$ by (49). The cross product on
$|q-\pi|\le cp$ is $W(cp)$ up to $O_A(c)$
since both normalized Fourier averages are
$1+O_A(c)$ there, including the displacement.
The remaining contribution is small by Cauchy–Schwarz,
(48) and the two norm limits, on sending $c\downarrow0$.
This proves (57).

In the sum defining the left of (56), the coefficient
of $B_j$ is
$$
 -i\big(\overline{(u_p)_j}(P y)_{j+1}
            -\overline{(u_p)_{j+1}}(P y)_j\big).
$$
Its norm on the retained region is $O_{M,u}(p)$,
and its difference under a two-site step is
$O_{M,u}(p^2)$. Indeed each packet or projected
Majorana there has size $O_{M,u}(\sqrt p)$
and two-step difference $O_{M,u}(p^{3/2})$
by the support and CAR. Freeze each parity separately
on $I$. The total cost is $O_{A,M,u}(bp)$,
including boundary remainders. The frozen terms
commute with all slow bonds. Their contribution
tends to zero by (57) and
$\|P_\sigma(D_*-\sigma d)\psi\|\to0$.
The discarded tails cost $o_A(1)$ at fixed $M$
by the rapid decay of the envelopes times the
projected Majorana bound, using the summable
envelope tails in the scaled coordinate. This
proves (56).

The uniform $b_*T$ term costs $O_u(p)$ on the
packet. For the other numerical terms one may
drop $P$ since staggering only exchanges the two
supports. The Fourier matrix of $V_{\rm a}$ there
is $-2\cos(px)Y$. Hence the numerical replacement
of $X+K$ tends on these packets to multiplication by
$$
  2\big(xZ-\epsilon\sigma dY+\sqrt{x^2+d^2}\,I\big)
                          =4\sqrt{x^2+d^2}\,\Pi_\sigma(x).
$$
Taking (56) first at fixed $M$ and then using (50)
shows that $Y_p(\Pi_\sigma u)P_\sigma\psi$ tends
to zero in norm. We divided the test function by
$4\sqrt{x^2+d^2}$, which is smooth since $d>0$.
The adjoint involution exchanges the positive and
negative subspaces. Move positive parts to the right
and negative parts to the left using the CAR. Their
endpoint errors vanish by the annihilation bound
and the uniform packet norm. This proves (55) and
Wick's rule for every fixed product.

## Total active excitation density

One can retain a positive multiple of
$p\sqrt M\,N_{\rm hi}$ on the right of (44).
In fact $12p\sqrt M$ per high mode was reserved,
and the normal bound there uses $4p(1+\sqrt M)$.
The other commutator error is already $o(p^2L)$
by (33). The same saturation argument as in (50)
therefore gives
$$
 \lim_{M\to\infty}\limsup_{p\to0}\limsup_{L\to\infty}
           \frac{\langle N_{\rm hi}\rangle}{pL}=0 .
$$
For modes $k=px$ and $k=\pi-px$ with $x>0$ the
diagonal occupation from (55) is, in weak scaled
averages on either end,
$$
                 n(x)=\tfrac12(1-x/\sqrt{x^2+d^2}).
$$
Indeed $Y_p$ on one such component is a sum of
$\sqrt2 c_k$ with conjugated packet coefficients.
In the unconditioned translation average all
off-diagonal momenta vanish. Testing against
squared smooth packets gives the claimed averages.
One may restrict to $0<x<M$ by approximating the
interval with smooth cutoffs, since every lattice
occupation lies in $[0,1]$. Thus the two ends
contribute $2\int_0^M n(x)\,dx/(2\pi)$ to
$\langle N_y\rangle/(pL)$ in the limit.
Sending $M\to\infty$ gives (54).

Codex GPT-6, 2026-12-19. Analytic argument.
No independent review.
