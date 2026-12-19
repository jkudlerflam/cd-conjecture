# From seven physical states to any even tape length

**[Proved, iterated leading coefficient.]** For each even $n\ge2$
a one-site translation-invariant Hermitian nearest-neighbor spin
chain at microscopic $d=7$ has a selected leading free coefficient
with chiral Virasoro charges $c_L=c_R=n/2$. The selection uses the
unrestricted spectrum. Take the two limits in the [memory
construction](README.md), then the weak release expansion at fixed
small positive read strength, then its weak-read coefficient, all
on fixed rings of length $J(n+3)$, $J\ge3$. Take the infinite
chain of the resulting coefficient in one translated layout.
This order is essential. Establishing a CFT of the microscopic
model at fixed couplings and matching the velocities remain open.

## Specification

Use (1) in [the memory construction](README.md) with a positive
factor $\mu$ on $N_M$ and on the explicit $P_+$ term, and a
factor $\sqrt\mu$ on the $X_i$ term. This multiplies (2) by
$\mu$. One can set $\mu=1$, or $\mu=1/n^2$ for a wider interval
of marker prices. In general take $0<\mu\le1$. Write
$m=2+2\mu$. The additional terms $K$ are the following sums
over sites or bonds.

* Use $(2+\mu)N_C+N_{MC}+N_{FC}+\epsilon^2\nu N_M$.
  The two endpoint costs are oriented as written.
* Use these rightward hops and their adjoints for bits $x=0,1$,
  $$\begin{array}{cc|r}
      \text{from}&\text{to}&\text{entry}\\\hline
      Ax&xA&-(-1)^x\\
      Bx&xB&-1\\
      Ax&(1-x)B&t\\
      Bx&(1-x)A&-t(-1)^x .
  \end{array}$$
  Add $\sqrt t(F\otimes X_C+Y_C\otimes F)$ with Pauli matrices
  on the ordered pair $(A,B)$, zero elsewhere.
* For each $s=A,B$ put
  $R_s=|s\rangle\langle F|+|F\rangle\langle s|$.
  Release with
  $\epsilon\sum_s(P_{M_s}\otimes R_s+R_s\otimes P_{M_s})$
  where $P_{M_s}$ projects onto the indicated memory letter.
* On the two data letters use $-\epsilon^4 t^3 X\otimes Y$,
  zero outside adjacent data pairs.

We choose $t>0$ sufficiently small for the specified $n,\mu,\nu$,
then $\epsilon>0$ sufficiently small at fixed volume. In
particular take $2t+2\sqrt t<\mu$. After the two eliminations
at $\epsilon=0$ the carriers cost at least $\mu-2t-2\sqrt t$
each by a row bound on their moves. The memory terms are
positive semidefinite. The zero space therefore consists of pure
data or records $F{+}F$ with at least one bit between successive
records. The records have to be flanked by flags, the flags
cannot be shared and consecutive flags are forbidden. This
argument includes zero or one memory on the full ring.

## From flags to labeled cuts

In the compressed Hamiltonian the positions of the memories and
the number of bits in each gap are conserved. Starting from a
neutral gap of $k\ge1$ bits, the ordered string of its nonbits
is always two letters, each a flag or a carrier. A flag can
only occur at its original end. A carrier cannot cross the other
letter. Thus the first nonbit is the left port and the second
the right port even when both are carriers. With the bits kept
in order, replace a flag by an empty port and a carrier by its
species and the number of bits to its left. This is an isometry
onto the labeled configurations with strictly ordered cuts when
both are occupied. Conversely interleaving the two nonbits in
the specified positions gives a regular word. The ban on $CC$
enforces exactly strict order for two carriers. One can reach
an occupied cut at an empty opposite port's flag.

An emission puts the carrier at the near end, with its memory
letter, and only the same species can return there. A carrier
at cut zero has precisely one of $MC,FC$ on its left. No other
cut has either cost. The far turns at $FC,CF$ occur only for
the head from the right and left end respectively. With both
ports occupied neither head can reach its far end. These
observations identify every projected hop, cost and turn with
the [noncrossing model](../sequential_release_20261219/COLLISION.md).
They also hold at $k=1$. A junction pays $\mu$ if at least one
port is out, so counting $\mu$ per carrier gives mass $m$ and
leaves the discount $\delta=-\mu$ for two emissions **from one
memory**, and a neutral gap $\Delta=\mu$. The marker price is
constant on each such sector. The data term acts also on
occupied tapes, but only its neutral restriction contributes
through order four. On that space it equals
$\epsilon^4 t^3 i\sum_{j<k}\beta_j\beta_{j+1}$ per tape with
$\beta_j=Z_{<j}Y_j$.

## Selection at second order

Each gap contributes $\nu-F_k(t)$ to the coefficient of
$\epsilon^2$, counting one memory per gap. Here $F_k(t)$ sums
the two near-end inverse entries, each averaged over the two
injected species. These are scalars by the [terminal
identity](../edge_readout_20261219/README.md#exact-form-and-duality).
After a single emission only the emitting port can reabsorb
its head. This is true also with just one memory on the ring,
since its other flag is still present. Pure data has coefficient
zero.

At $t=0$ the inverse is for a path on $0,\ldots,k$ with
hopping $-1$ after a gauge, mass $m$ and a unit surcharge at
zero. Put $U_{-1}=0,U_0=1$, $U_{j+1}=mU_j-U_{j-1}$,
$L_j=U_j+U_{j-1}$. Endpoint minors and the recurrence give
$$
 F_k(0)=\frac{U_k+L_k}{L_{k+1}},\qquad
 D_k=F_{k+1}(0)-F_k(0)=\frac{m+3}{L_{k+1}L_{k+2}} .
$$
Indeed the two cross numerators for the difference are constant
by the recurrence, with values $1$ and $m+2$. Thus $D_k$
is strictly positive and strictly decreasing. Define
$$
 s=(D_{n-1}+D_n)/2,\quad \sigma=(D_{n-1}-D_n)/2,\qquad
 \nu_*=F_n(0)-(n+3)s .
$$
Then $\nu_*-F_k(0)+(k+3)s\ge\sigma |k-n|$ by summation.
For **any** $|\nu-\nu_*|<(n+3)\sigma$ the line with slope
$s_t=(F_n(t)-\nu)/(n+3)$ is strictly supporting for all
sufficiently small $t$. In detail, if $\rho=2t+\sqrt t<2\mu$,
the inverse identity bounds $|F_k(t)-F_k(0)|$ uniformly by
$e=2\rho/[2\mu(2\mu-\rho)]$. For $k\ne n$,
$$
 \nu-F_k(t)+(k+3)s_t\ \ge\
 \left[\sigma-\frac{|\nu-\nu_*|}{n+3}
                -e\left(2+\frac1{n+3}\right)\right]|k-n| .
$$
Take the bracket positive. Then $s_t>0$ since $s>\sigma$.
Summing over gaps proves strict selection of the translated
period $n+3$ layouts, also beating pure data.

With $m=2\cosh\theta$, we have
$L_j=\sinh((j+1/2)\theta)/\sinh(\theta/2)$.
For fixed $\mu$ the price half-width $(n+3)\sigma$ decays
exponentially up to a polynomial factor. For $\mu=1/n^2$
we have $n\theta\to\sqrt2$, $L_{n+r}=\Theta(n)$ at each
fixed offset and $L_{n+2}-L_n=\Theta(1)$. Thus $\sigma$
is of order $n^{-3}$ and the price half-width is of order
$n^{-2}$. This is a statement about the price in the second
coefficient. The read constraint, the release hierarchy and
small mode velocities remain costs.

## The free coefficient

On the selected layouts there are at least three distinct
junctions. Apply the [fourth-order
kernel](../sequential_release_20261219/README.md#the-fourth-order-kernel)
and the [shared-tape calculation](../sequential_release_20261219/COLLISION.md).
Here are the adjustments for the variable mass and memory
energy. At zero read and turn, the one-head leg spectrum is
at least $2\mu$, the two-head spectrum after the discount is
at least $3\mu$, and the neutral record gap is $\mu$. Thus
all the expansions used there converge for sufficiently small
$t$ at fixed $n,\mu$. The independent species traces on a
shared tape still require an even number of reads and an
even number of turns for each head. Terms through three reads
therefore have just the scalar and the canceling anti-Hermitian
products in that proof. The price commutes with the entire
return within a layout.

For the other returns, the leading single-leg profiles
$2t^{3/2} f$ are common to the two legs up to the same
convention for sign. In the [cofactor
proof](../edge_readout_20261219/README.md#rank-for-both-coupling-limits)
replace the variable $x=s+4$ by $x=s+m$, leaving every
polynomial pivot unchanged. In particular the $n$ functions
$f_i$ are independent. If $g_i(u)=\int_u^\infty(v-u)f_i(v)\,dv$,
the link matrix at order $\epsilon^4t^3$, divided by four,
is
$$
 \mu^2\int_0^\infty e^{\mu u} g(u)g(u)^t\,du
 +[-g'(0),g(0)]\begin{pmatrix}2/\mu&1\\1&\mu\end{pmatrix}
                      [-g'(0),g(0)]^t .
$$
This is formula (2) of the fourth-order kernel. The heat
coefficients at fixed $n$ decay as a polynomial times
$e^{-2\mu u}$, so both integrations and the weighted product
are valid. The integral is positive definite by $g''=f$,
and the finite matrix is positive definite as well. With
$\alpha_j=Z_{<j}X_j$ and $P$ the tape parity this couples
$\alpha_i$ on one tape to $iP\alpha_j$ on the next with
the overall minus sign of that formula. The
[Majorana count](../two_rail_turn_20261219/EXACT.md#modes-at-fixed-mixing)
therefore gives $n$ nonzero slopes of each sign with
multiplicity, with the even spectator paths gapped. The
charges stated above refer to this free coefficient after
subtracting scalars.

## Costs and checks

Use onsite matrix units and products of two matrix units
with $|0\rangle\langle0|$ eliminated by the identity, assigning
all one-site terms to the onsite sum. No scalar or telescoping
bond is retained. In this basis there are 11 onsite entries
(one flag, four flag-memory, four memory and two carrier)
and 71 bond entries. The latter count is 4 for $MM$, 4 for
$T$ and its adjoint, 9 for the remaining diagonal penalties,
8 each for the two terms with $d_i$, 6 for the endpoint,
16 for hopping, 4 for turns, 8 for release and 4 for data.
Adjoint entries count separately. With the hop fixed to one,
the displayed family has six adjustable real numbers
$U,N,\mu,\epsilon,t,\nu$ before choices of $\mu,\nu$.
In the stated hierarchy the literal magnitude ratio is
$U/(\epsilon^4 t^3)$. The short memory and single releases
come with many entries and large ratios. The
[five-state construction](../d5_recorded_20261219/README.md)
already reaches smaller microscopic dimension.

Codex GPT-6, 2026-12-19. No independent review.
Run `python3 ports.py` and `python3 spacing.py` here, standard library,
about four seconds total. The [port check](ports.py) compares
physical bond rows to the ordered-cut rules for all bits,
species, endpoints and memory labels through five bits
([counts](ports.txt)). The [spacing check](spacing.py)
compares the exact continued fractions, minor differences
and support inequalities through 256 gap lengths at mass
four and for selected rescaled examples
([widths](spacing.txt)). The arbitrary-length claims use the
proofs, including the linked transfer arguments.
