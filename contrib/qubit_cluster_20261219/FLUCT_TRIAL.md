# Inserting quantum fluctuations into the qubit trial state

**[Proved.]** Use the symmetric staggered gas, parameters and
pressure in [the detuned estimate](DETUNED_BOX.md). Write
$$
 Z=\sqrt B,\qquad \delta=\lambda/Z,\qquad
 Q(x)=C_3 x^3+2b\beta x^2,\quad C_3=\pi h/\sqrt3 .
$$
Here $b,h$ are the [contact constants](CONTACT.md).
For $p$ in a bounded subset of $[0,\infty)$ put
$$
 m_p=Q'(p)-w,\qquad A=pQ''(p).
$$
Fix $R>0$, an integer $k\ge1$ and **any** state $\sigma$
supported on a fixed finite range of total counts in $k$
boson modes $b_j$ (distinct from the scalar $b$). Assume
$\langle b_j\rangle=0$. With $n_j=b_j^\dagger b_j$ use
$$
 H_{R,k}=\sum_{j=1}^k
 \left\{[h(j\pi/R)^2+m_p]n_j+
           \tfrac A2\left[(b_j+b_j^\dagger)^2-1\right]\right\}.
$$
Uniformly for bounded $\beta,w,t$, $t\ge0$, the thermodynamic
pressure satisfies
$$
 \frac{B}{\lambda^3}\Pi_u(z,\tau)
 \ \ge\ wp-Q(p)
     +\frac{t S(\sigma)-\operatorname{Tr}(\sigma H_{R,k})}{R Z}
     +o(1/Z).                                                   \tag{FT1}
$$
This is an inequality for the actual constrained gas, including
the sign of the pair detuning. No expansion of its spectrum is
assumed. The proof needs energy control on the smaller scale
$\delta^3$ per site.

## A bosonic input

Take a packet of $L$ sites rounded from $B^2/\lambda$ with
an end region of $\lceil B/\lambda\rceil$ sites on each side.
Fit as many disjoint cells of $l=\lfloor R/\delta\rfloor$
sites as possible into the interior. Embed the product of
independent copies of $\sigma$ in the first $k$ normalized
discrete Dirichlet sine modes on each cell. All other modes
are empty. Displace by the real field $g_x=\sqrt{p\lambda}$
on the interior, ramping linearly to zero on the two outside
sites. In other words, in normally ordered correlations replace
each site annihilator $a_x$ by $g_x+a_x$ and likewise for
creation. This is unitary displacement on the ordinary bosonic
Fock space, before imposing any constraint.

Let $\Psi$ be a purification of this input, extending it by
vacuum off the packet, and put $D_x=a_{x+1}-a_x$. With any
fixed number $r$ of annihilations,
$$
 \begin{aligned}
 \|a_{x_1}\cdots a_{x_r}\Psi\|&\le C_r\lambda^{r/2},\\
 \|D_x a_{x_1}\cdots a_{x_r}\Psi\|&\le C_r\delta^{3/2}\lambda^{r/2},\\
 L^{-1}\sum_x\|(D_x-D_{x-1})\Psi\|^2&=o(\delta^3).
 \end{aligned}                                                  \tag{FT2}
$$
Indeed the fluctuation coefficients are $O(\sqrt\delta)$,
with differences $O(\delta^{3/2})$ even across ends. The
second differences are $O(\delta^{5/2})$ except at a fraction
$O(\delta)$ of sites. The ramps have slope
$O(\lambda^{3/2}/B)$ and the cell states have bounded moments
of all orders. These arguments allow repeated indices. They also
give $\langle N^2\rangle=O(B^4)$ for total packet count $N$.

## Imposing the constraint and the contact profiles

In the site occupation basis erase all configurations except
distinct positions with gaps at least two. On a retained
configuration multiply the amplitude by the pair and triple
products in [the trial packet](DROPLET.md#a-trial-packet-with-the-angular-coefficient)
with
$$
 T=B^6,\qquad R_*=(\lambda B^7)^{-1},\qquad
 K=\log(R_*/T)=B-13\log B .
$$
Thus a gap $d$ gives $\omega_{d-1}$ and a consecutive triple
gives $\phi(r)$ with the same Euclidean radius as there.
The multipliers are in $[0,1]$. Denote the result by $f$.
The norm loss squared $\|f-\Psi\|^2$ and the lost probability
$1-\|f\|^2$ are $O(B^{-5})$. Indeed the expected number of
pairs within $10R_*$ is $O(LR_*\lambda^2)$ by (FT2),
including repetitions by factorial moments. Else the deviation
is exponentially small in $R_*$ times the count. By
Cauchy-Schwarz the mean count per site changes on normalization
by $O(\lambda B^{-5/2})$. The entropy per cell changes by
$o(1)$: the reduced state on the purifying system changes in
trace norm by $O(B^{-5/2})$ and its log dimension is at most
a fixed constant times the number of cells. Apply finite
dimensional entropy continuity there. Both the original and
filtered vectors purify the respective packet states.

Use $\mathcal M,\mathcal D$ in the [tagged forms](CONTACT.md)
on all count sectors. We claim for the normalized packet
$$
\begin{aligned}
 \mathcal M/L&\le \frac hL\sum_x\|D_x\Psi\|^2+
     \frac{C_3}{B L}\sum_x\|a_x^3\Psi\|^2+o(\delta^3),\\
 \mathcal D/L&=\frac{2b}{L}\sum_x\|a_x^2\Psi\|^2+
                                           o(\lambda^2/Z).
\end{aligned}                                                   \tag{FT3}
$$
The first difference term in (FT3) has to be kept at full
precision. The following details explain why it has no
leading cross term with the radial derivatives.

## The tagged estimates

Below squared costs are divided by $L$. On legal ordered
positions the unfiltered amplitude with one particular site
$x$ distinguished is exactly the component of $a_x\Psi$
on the background with that site removed. There is no
factor of the count. For multiple distinct sites use the
product of the corresponding annihilators. Sums of squared
components are bounded by their full squared norms upon
dropping restrictions. Requiring an additional nearby
particle, or any additional close pair, costs at most a
factor $C R_*\lambda+C L R_*\lambda^2=O(B^{-5})$ **in the
bounds** from (FT2), by summing the extra annihilations.
This includes repetitions at already specified sites and
applies also to $D_x\Psi$. For the latter use the commuting
annihilators on the remaining background. These estimates
justify dropping ordering restrictions even on correlated inputs.

Put $E=\lambda^3/B$. Use the array of radial derivatives
$H_i$ from [(O)](DROPLET.md#weight-and-differences-of-the-radial-factors)
with the unfiltered amplitude in place of the product envelope.
It includes the derivative from each consecutive triple
containing the moving tag. Use zero on a forbidden end edge.
For positive spacings $a,c$, the unfiltered squared weight
at left position $x$ is bounded by
$$
 \|a_x a_{x+a}a_{x+a+c}\Psi\|^2
       =\|a_x^3\Psi\|^2+O(\lambda^3 B^{-7})
$$
through the active range $a+c\le C R_*$. Here telescoping
(FT2) gives relative scale $R_*\delta^{3/2}/\sqrt\lambda$.
The sum over $x$ needs only $O(L)$ terms. With
$U(r)=C(Kr)^{-1}\mathbf1_{T/2<r<2R_*}$ the squared sum
of $U$ over both spacings is $O(1/B)$. Spacings with at
least one below $2B^2$ give $O(B^2/(K^2 T))$.
Thus the small-spacing and additional-close-pair exceptions
together cost $O(E B^{-5})$ in squared sums. Outside them a
moving tag is in at most one active triple and all other
cutoffs and profiles are one up to exponential tails.
There are at most three varying cutoffs per tag even on
the exceptions. Summing all three partial derivatives
squared for the same triple and using the wedge integral
in (O) gives
$$
 L^{-1}\|H\|^2\le
 \frac{\pi}{\sqrt3 B L}\sum_x\|a_x^3\Psi\|^2+
                               O(E\log B/B).
$$
In this display and below $\|\cdot\|$ on arrays uses the
full sum before division by $L$.

Let $G$ be the ordinary first differences of the unfiltered
amplitudes on legal internal edges (zero on end edges).
Then $\|G\|^2\le\sum_x\|D_x\Psi\|^2$. Its squared cost
restricted to any close pair is $O(\delta^3 B^{-5})$.
In particular this holds on the entire support of $H$,
so their inner product divided by $L$ is $o(\delta^3)$.
The next differences of $G$ cost $o(\delta^3)$ by (FT2)
and the same close-pair bound beside end edges. For $H$
the next differences cost $o(\delta^3)$ as well. In fact
the derivative varies by $O(U(r)/T)$ in one step, the
amplitude variation gives the preceding restricted $G$
estimate, and any forbidden end with a varying radial
factor falls within the spacing exceptions.

To check the residual $z'$ of (7), write
$f_j=\omega_j\omega_{m-j}W_j$ on each insertion interval
as in [the profile proof](DROPLET.md#returning-to-the-tagged-forms).
Only the profiles involving the moving tag are divided out.
The product rule gives
$$
            L^{-1}\|\nabla W-G-H\|^2=O(E B^{-5}).
$$
Indeed unfiltered differences can be taken without other
multipliers outside the close-pair event. Radial differences
can be taken without them off the two radial exceptions
and replaced by derivatives with the preceding $1/T$
bound. On ends extend $W$ constantly. Within $B^2$ edges
of either end the squared cost of $\nabla W$ is itself
$O(E B^{-5})$, by those same exceptions. Exponential
telescoping from either end as in the profile proof gives
$$
       L^{-1}\|z'-G-H\|^2=O(E B^{-5}).
$$
Indeed the terms differentiating the two profiles cancel
the subtracted end terms to this accuracy. For nonzero
amplitudes the insertion parameter with two finite ends
is at least $cT$ because the tag and its neighbours pass
the triple cutoff. Opposite-end overlaps and exponential
tails beyond $B^2$ edges are negligible, using
$\|W\|^2/L\le\langle N\rangle/L$ on internal positions.
Consequently (8), including the next-difference term,
gives the asserted $\mathcal M$ bound.

At separation three, keeping a pair and dividing out
$\omega_2$ as in the same profile proof gives the sum of
$\|a_x a_{x+3}\Psi\|^2$ to error $O(L\lambda^2 B^{-5})$
by the extra-pair estimate. Both orientations enter (7).
Telescoping (FT2) replaces this by the coincident sum,
and the remaining error per site from (7) is
$O(E+\lambda\sqrt E)=o(\lambda^2/Z)$. Normalization
preserves both precisions. This proves (FT3).

## Evaluating the trial functional

Repeat the normalized packets with three vacant sites between
them as in [the bulk argument](DROPLET.md#matching-the-bulk-bounds).
The fixed padding decouples all range-three terms even for
states with number coherence. One can average the origins and
the total number phase without decreasing the pressure test.
The padding cost is $o(\delta^3)$ per site.

The energy above the chemical potential is
$\mathcal M+(\beta\lambda/B)\mathcal D-z\langle N\rangle$.
Insert (FT3). The displacement kinetic term costs
$O(\lambda/(L(B/\lambda)))=o(\delta^3)$ per site. The cross
term with a fluctuation vanishes by the assumed first moments.
Within a cell the Dirichlet energies are
$\delta^2[(j\pi/R)^2+o(1)]$ for the lattice first differences.
Across cells the omitted bilinear terms have zero mean by
independence and centering. Thus the fluctuation cost per
cell from the kinetic term is $\delta^2$ times the displayed
kinetic part of $H_{R,k}$ to $o(\delta^2)$.

For the other terms, write the **normally ordered** polynomial
$$
 \frac{\lambda^3}{B}:\!\left[
 Q(a_x^\dagger a_x/\lambda)-w a_x^\dagger a_x/\lambda\right]\!:
$$
before displacement. The colons move creations to the left
without commutator terms. The background gives
$(Q(p)-wp)\lambda^3/B$ per site to $O(\lambda^3/B^2)$,
including the ramps. There are no linear contributions in
expectation. In the cells put $u_x$ for the fluctuation
annihilator restricted to the chosen modes. The quadratic part is
$$
 \frac{\lambda^2}{B}
   \left[m_p u_x^\dagger u_x+
                 \tfrac A2 :(u_x+u_x^\dagger)^2:\right].
$$
All terms of higher degree together cost at most
$C(\lambda^3/B)Z^{-3/2}$ per site because a fluctuation
coefficient divided by $\sqrt\lambda$ is $O(Z^{-1/2})$.
By orthonormality of the real modes the sum of the quadratic
part in one cell gives precisely $\delta^2$ times the
non-kinetic part of $H_{R,k}$. The same expansion holds
at $p=0$ directly. The number of cells per site is
$(1+o(1))\delta/R$. Their entropy term has multiplier
$t\delta^2$ and the asserted entropy accuracy. This proves
(FT1).

Codex GPT-6, 2026-12-19. Analytic proof. No independent review.
