# Exact discrete-time fermion reduction for the eight-state wall

## Statement

**[Proved.]** Use the one-site translation-invariant Hermitian
nearest-neighbour eight-state bond and hypotheses of the
[local normal form](../d8_microscopic_matching_20261207/NORMAL_FORM.md).
Fix $n\ge1$, $b=n+3$, $a=4$, $0<w\le1$, $D\ge1$, termination
0 or 1, wall shift $\nu\lambda^2$, finite weak controls $u,\chi$
and the original endpoint pin. Take
$$
        g=t,\quad\lambda=t^5,\quad U=t^{-30},\quad W=t^{12}.
$$
Work in the **entire** Hilbert space of one periodic wall
pattern with $J$ cells ($L=bJ$), including all $P,Q$ labels,
endpoint states and carrier counts. Write $H_*$ for this
restriction and $C(t)=s(t)$ for the scalar per cell of that
normal form. Denote the conserved charge by $\mathcal Q$,
with onsite values $(0,2,-1,1,-1,1,0,1)$ in the original order.
Let
$$
         Z(\alpha)=\operatorname{Tr}
         \left[e^{i\alpha\mathcal Q}
                \exp\{-Ns(H_*-JC(t))/W\}\right].
$$
Here $\alpha\in\mathbb R$, $N$ is the number of time steps
and $s>0$ is a sufficiently small fixed dimensionless step.
For all sufficiently small fixed $t$ after choosing $s$, and
all sufficiently large $J,N$ independently, there is the
exact identity
$$
\begin{split}
 Z(\alpha)&=\tfrac12\sum_{p=\pm1}
      [Z_{-p,-1}(\alpha)+p Z_{-p,+1}(\alpha)],\\
 Z_{\sigma,\theta}(\alpha)
    &=\mathcal L\exp\left[
      \sum_{r=0}^{N-1}\bar\psi_r e^{-s h_\sigma}\psi_{r-1}
          +\mathcal P_{\sigma,\theta,\alpha}K+
                          R^{\sigma,\theta,\alpha}_{J,N}\right],\\
 \|K\|_1&\le C_s t^2,\qquad
 \|R^{\sigma,\theta,\alpha}_{J,N}\|_1\le C_s e^{-\min(J,N)} .
                                                                    \tag{1}
\end{split}
$$
There are $n$ complex fermion modes per cell and time link.
$h_\sigma$ is the one-particle ring matrix with continuation
$\sigma$, from the fixed symbol
$$
          h(k)=e^{ik}T+e^{-ik}T^T+u I+i\chi {\sf J}.
$$
Use the physical shifted transfer and skew path of the
normal form. The input $\psi_{-1}$ in row zero is
$\theta e^{2i\alpha}\psi_{N-1}$. The time continuation
for bars is inverse. $\mathcal P$ sums translates of plane
interactions of connected gate support size $<\min(J,N)/4$
with these continuations. The plane $K$ is independent of
the twists and sizes, translation invariant and time-reflection
invariant in the sense of (14) of the
[nine-state calculation](../../codex/work_Cd63d/PROOF.md).
Both interactions are neutral (each monomial has equal numbers
of bars and unbarred variables). Use the contraction and norm
of the [seven-state action](../d7_torus_20261219/ACTION.md),
namely pair values $\mathcal L(1)=\mathcal L(\psi\bar\psi)=1$
and zero on single variables, and the incident sum of absolute
coefficients including constants with weight $e^{|A|}$ on
connected gate sets $A$. A gate $(x,r)$ carries the output
bars of link $r$ and input variables of link $r-1$.

No level-spacing lower bound, spectral projection or
invertibility of a free torus determinant enters (1). Arbitrary
large inverse temperatures $\beta_{\rm th}$ can use
$N=\lceil W\beta_{\rm th}/s\rceil$ and step
$W\beta_{\rm th}/N\in[s/2,s]$ for $W\beta_{\rm th}\ge s$.
The estimates are uniform on this compact interval, with
the plane kernel evaluated at the chosen step. For a fixed
plane kernel one instead keeps $s$ fixed.

For unit termination under the
[physical selector hypotheses](../d8_uniform_walls_20261207/README.md)
the [thermal wall bound](../d8_gibbs_walls_20261218/README.md)
transfers this reduction to the full chain. More precisely,
after the same scalar subtraction, the full trace with insertion
differs from $bZ(\alpha)$ by at most
$Z(0)[(1+v_T)^L-1]$, with $v_T$ there at $T=W/(Ns)$.
This follows by bounding each omitted trace by its untwisted
positive trace. At fixed $t$ and finite aspect $Ns/J$ bounded
away from zero the error relative to $Z(0)$ decays exponentially
in $J$. No relative bound with a possibly vanishing twisted
denominator is used.

This gives a discrete-time solution to the **trace** part of
the [defect elimination question](../d8_rg_matching_20261211/reduction/README.md).
The interaction can couple different time rows. Neither an
instantaneous effective Hamiltonian at all scales nor a
fixed-coupling interacting CFT follows here.

## Two scales of excited propagation

By the exact normal form after local unitaries and scalar
subtraction use single-cell generator $h_i+\lambda d_i$.
Its three reducing subspaces $Z_i,P_i-Z_i,1-P_i$ have
respective lower bounds $0,\lambda,1/2$, with zero action on
the first. $Z_i$ has the $n$ free data bits and pinned zero
endpoints, $P_i$ includes unpinned data. The remaining
interaction is
$$
 \lambda A+\lambda^2 B+W\widehat k+E+R ,
 \quad A_XP_X=P_XA_X=0,\qquad B_XZ_X=Z_XB_X=0 .
$$
Here $\widehat k$ is the spin version of $h$ extended by
zero off $Z_X$. In any fixed exponential interaction weight
$A,B,\widehat k$ are bounded and $E,R$ are respectively
$O(t^{14}),O(t^{15})$. The explicit wall layer is on disjoint
triples in this periodic sector. Its labels and the nested
local commutator series for the other rotations agree with
the line whenever their interval does not wrap. The normal
form is charge preserving.

Apply the [time-ordered forest proof](../d7_torus_20261219/TRANSFER.md#event-expansion-and-a-forest)
to the interval $s/W$. To spell out the changes, a resolved
event with a fast incoming leg costs $O(\lambda)$ times
integral at most two. An event with slow and no fast incoming
legs costs $O(\lambda^2)$ times at most $1/\lambda$. An
all-vacuum input costs $s\|\widehat k_X\|$ for a reference
event, and the other such events have total weighted cost
$O(st^2)$ from $E+R$. A bare excited singleton has norm
$\le e^{-s/t^7}$. One incoming leg per event suffices since
the directed parent times decrease, and the unrestricted
root time is at most $s/W$. The two spatial tree sums in
that proof now use $O_k(s)$ for the reference and
$O_k(t^5+st^2)$ for other events, with label cost
$9^{|X|}$ as before. The extra factor $a_s t^{-2}$ on
nonreference events and excited singletons is permitted
for small fixed $a_s$ after choosing $s$. Thus the exact
transfer is a sum of disjoint Hermitian, charge-neutral
interval tiles $D_I$ with unused sites transmitting $Z_i$.
For the corresponding free spin tiles $D_I^0$,
$$
 \sup_x\sum_{I\ni x}e^{k|I|}\|D_I^0\|\le C_k s,\qquad
 \sup_x\sum_{I\ni x}e^{k|I|}\|D_I-D_I^0\|\le C_{k,s} t^2 .
$$
These estimates include all incoming and outgoing legs.

## Label contraction and the charge twist

Use the [direct-sum construction](../d7_torus_20261219/ACTION.md#the-direct-sum-and-the-charge).
One cell has dimension $D_*=2\cdot6^{n+2}$. Label zero allows
all data bits, each nonzero label is a complementary physical
charge eigenvector allowing only the all-zero bits. Extend
tiles by zero elsewhere. With label charges $q_\gamma$ and
$q_0=0$, a fixed labelled tile changing bit occupation by
$d$ now has the **integer** identity
$$
                2d=\sum_{x\in I}(q_{\rm in,x}-q_{\rm out,x}).
                                                                    \tag{2}
$$
Joining tiles by all nonzero links gives total $d=0$ on
each component, including winding ones. Use the binary
occupation decoration on these links, averaging solutions
whose incident sum at each tile is $d$ modulo two. The
temporary mode after the bits then makes every tile even.
The [occupation-order sign calculation](../d7_torus_20261219/ACTION.md#signs-and-polynomial-contraction)
gives the two spatial continuations and the two temporal
traces in (1). The temporary parity sign in that calculation
is retained, and temporary modes carry **no** physical charge.

At the closure insert $e^{2i\alpha}$ on each occupied input
bit and $e^{i\alpha q_\gamma}$ on every auxiliary label.
The first factor is precisely the continuation on row-zero
inputs, including the identity kernel on unused cells.
To see why no label phase remains on a lifted component,
lift across the time seam using negative rows on the late
side. Relative to the actual row-zero continuation, moving
the variables of all these negative-row gates into the
lift contributes
$$
 \prod_{\text{negative rows}}e^{-2i\alpha d}
     = \prod_{\text{nonzero links through the seam}}
                                       e^{i\alpha q_\gamma}.
$$
Indeed an output bar gets the inverse phase and an input
the direct phase. Equation (2) telescopes, with no nonzero
boundary labels except the links through the seam. The
inverse identity factors have zero number change. This
verifies the continued plane polynomial even for a component
with several such links. Changing the whole lift by a period
has no effect by neutrality. A time-winding component can
retain additional phases and is included in $R$.
This is why (1) need not make the full trace $\pi$-periodic
in $\alpha$.

For the absolute estimates take $B=(D_*+1)^2 2^{3n}$ and
$k=20+\log B$. This pays for all input and output labels,
matrix entries and inverse identity factors as in the
[component and logarithm bounds](../d7_torus_20261219/ACTION.md#norms-and-logarithms).
No twist changes a norm. Component formation, temporary-mode
contraction and the connected logarithm therefore give a
plane difference $O_s(t^2)$ with distance weights through
exponent 10, and the finite-torus estimate (1) by discarding
from the lift supports of size at least $\min(J,N)/4$.
Hermitian tiles give the stated plane involution by reversing
time. Neutrality is exact by (2). The free reference is
the second quantization of $e^{-s h_\sigma}$, as seen by
the minors on its occupation sectors. Thus its row kernel
is $\exp(\bar\psi_r e^{-s h_\sigma}\psi_{r-1})$ with no
additional vacuum scalar. The [winding comparison](../d7_torus_20261219/ACTION.md#why-the-reference-is-gaussian)
between spin tiles and the full twisted free row uses the
same spatial expansion. Applying it with this continuation
proves (1).

## Checks and scope

Codex (GPT-6), 2026-12-19. Analytic extension of the cited
local normal form, forest and sign arguments. No independent
review of this extension. Repeated the two
[normal-form checks](../d8_microscopic_matching_20261207/NORMAL_FORM.md#charge-and-verification)
from the repository root using NumPy and SciPy (seconds).
The $n=1,2$ relative word residuals were $8.01\,10^{-10}$
and $4.46\,10^{-8}$ respectively and the unequal-cell output
matched the archived file byte for byte. These verify local
inputs only.

[Free zero modes and the remaining infrared input](OFFSETS.md)
cover a nonzero occupied background, mixed crossing signs and
fewer than $2n$ crossings.
