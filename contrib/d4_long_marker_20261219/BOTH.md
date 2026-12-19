# Equal two-sided releases select arbitrary tape length on four states

**[Proved, successive limits at each fixed size.]**
For every $N\ge1$, take $L=(N+7)J$ with $J\ge2$.
The bond below has a low packet converging to
the translates of
$$
                       1AAAAA1\,d_1\cdots d_N
$$
per cell with independent bits, dimension
$(N+7)2^{NJ}$. The comparison is over the **whole**
ring. Both contacts in [the passage model](COHERENT.md)
are present with **equal** strengths, and both read
terms are active. In particular the layout with a
single marker can move by two sites at the spacing
order. A sharp bound keeps even that competitor above
the packet. This establishes spacing in the model with
a displaced passage. It leaves intercell transport
within the packet and a CFT identification open.

## One physical nearest-neighbour bond

On $0,1,A,B$ use [(6)](GUARDS.md) with
[(17)](COHERENT.md#specification), $r=4/5,c=5/9$,
$u=v=\epsilon$, and $K$ the [two walks and two
reads (11)](WALKS.md) plus
$\epsilon^2(8/49)\nu(N_C-N_{AA})$. Use
$$
 w=\frac{40}{63},\quad \delta=\frac{w}{8(N+4)^3},\quad
 p=\frac{10}{21}-\delta,\quad
 m=2w+4\delta,\qquad h=l=\delta.                                \tag{22}
$$
The price interval for $\nu$ is specified below.
Take $U,a,b$ to infinity in order, then $\epsilon$
down to zero. With $N$ fixed, the free scale and
price choices in this schedule are $U,a,b,\epsilon,\nu$
in the given units. In the literal basis before sharing
the site terms there are generically 25 reversible
matrix-unit pairs, eight diagonal bond entries and two
equal site prices. The 18 pairs of (17) overlap the
eight of (11) at $B1\leftrightarrow1B$. In addition to
the hierarchy of (17), the read to hop ratio is
$1/[8(N+4)^3]$. Compared to [the one-sided model](SPACING.md)
this requires more entries and more separation of scales.

## The first derivative out of the zero space

At zero contact the open-run costs from
[the five-run calculation](COHERENT.md#five-run-selection-at-zero-contact)
are zero at length five and $2\delta$ at length three.
Relative to the prices there, the cost of length $k$
changes by $(k-5)(1/7-\delta)$. For lengths two and
four use the old costs $67/63,47/189$ directly.
All lengths greater than five still cost at least
$1/5$. Singletons cost at least
$m-2w-|h|-|l|=2\delta$ after compression of the walks
and reads. The full A ring has strictly positive price.
Thus the zero space consists exactly of all guarded
five-run layouts and the data ring.

The limiting square (10) is the norm squared of a
linear target after a **fixed orthogonal projection**
in the edge metric. Write the projected map as
$R_0+\epsilon R_1$ in this paragraph. On the zero
layouts $R_1$ vanishes since there are no B's.
Consequently $R_1^\dagger R_1$ has zero compression
there. The one-derivative action is $R_1^\dagger R_0$.
It consists precisely of the following replacements
at each five-run, with all exterior letters unchanged:
$$
             AAAAA\longmapsto
                -\tfrac27 B1AAA+\tfrac27 AAA1B .                 \tag{23}
$$

For clarity, the distinguished edge residual of
$R_0$ on each marked run is supported on its one-B
high block. The independent minimizing auxiliary
with the alternating single zero on this run works
with any guarded exterior, including a shared guard
1, by the zero-contact proof of (18). To pair that
residual against $R_1$ one may use the **raw** contact
target by orthogonality. For an $AB$ charge the reverse
contact puts $B1$ on the edge. Any preceding A on
the same run would give a forbidden AB. Hence the
edge must be the first. Likewise the $BA$ charge
can come from $1B$ only on the last edge. Both
preimages are legal even next to a shared guard.
Their pairings with $-2c\mathbf1$ are those of
$e_1,-e_3$ in $H_3$, giving (23). This argument
needs no formula for the contact square on arbitrary
multi-head states.

## The second coefficient

The compressed first derivative vanishes. The
second coefficient is the price minus the return
through the inverse of the positive zero-contact
complement. Divide it by $8/49$ throughout. On a
layout label each gap by $d$ if it has $d+2$ data
sites, starting at $d=-1$ for a shared guard.

Emission into that gap leaves a fixed three-run and
one B on the adjacent tape. The new guard is the 1
in (23). The old near guard, if unshared, becomes
one additional ordinary bit prepared in state 1.
The far guard stays fixed, also when the original
guard was shared. The resulting tape thus has
$y=d+1$ ordinary bits, and scalar diagonal
$z=m+2\delta$ including the three-run. Use $G_y$
from [(15)](SPACING.md#strict-concavity-with-both-reads)
at this $z,w,h,l$. The endpoint return to B is
$G_y I$ on the full tape, so the extra prepared
bit does not change the answer.

For at least two markers the shortened run is
unique, and its two sides face different gaps.
The walks preserve the shortened run, all other
markers and the occupied gap. Thus only restoration
at the emitting end can return to a zero layout.
Both adjacent markers contribute to each gap with
squared amplitudes $4/49$ each. This gives the
complete normalized coefficient
$$
                    \sum_{\rm gaps}(\nu-G_{d+1}).                \tag{24}
$$
The data ring has coefficient zero.

For **one marker** the two possible injections
can instead lead to the same shortened run from
two distinct marker positions. The diagonal part
remains (24). For each direction the injection
with its coefficient removed is an isometry from
the one-marker space into an endpoint, since the
shortened run and direction identify the original
position. The only extra part consists of one
cross term and its adjoint, each with normalized
factor $1/2$. By the [corner bound](PROPAGATION.md)
their total operator norm is at most
$$
                        1/[w(y+2)],\qquad y=L-6 .                \tag{25}
$$
In particular one cannot replace the one-marker
operator by a scalar without a further argument.

## Supporting price including the moving competitor

Set $t=N+1$, $B=N+7$, $I_j=G_{j+1}-G_j$ and
$$
 \kappa=\tfrac12(I_{t-1}+I_t),\qquad
 \rho=\tfrac12(I_{t-1}-I_t),\qquad \nu_*=G_t-B\kappa .
$$
Take $|\nu-\nu_*|\le B\rho/2$ and put
$\kappa'=\kappa-(\nu-\nu_*)/B>I_t>0$. On adding
$\kappa' L$ to (24) the contribution per gap is
$$
        E(y)=G_t-G_y+\kappa'(y-t)\ge(\rho/2)|y-t|,
$$
by strict concavity (16), since $y+6$ physical sites
belong to the gap and its preceding marker. Equality
at zero therefore selects exactly the stated layouts
among those with at least two markers. The data ring
loses by $\kappa' L$.

For $y>t$ use the stronger estimate
$$
 I_j\le I_t \frac{(t+3)^2}{(j+3)^2}
       \le\kappa'\frac{(t+3)(t+4)}{(j+3)(j+4)}
       \quad(j\ge t),\qquad
 E(y)\ge\kappa'\frac{(y-t)(y-t-1)}{y+3}.
$$
The first inequality follows by multiplying (16),
and the second display for $E$ follows by summing
the telescoping fractions. With $a_+=z+\sqrt{h^2+l^2}$
and $2w\cosh\theta=a_+$, (22) gives
$\theta^2\le (N+4)^{-3}$. Using (21) and
$\sinh x/x\le1/(1-x^2/6)$ for $0\le x\le1$
by the power series, we get
$$
 I_t\ge\frac{1-1/[3(N+4)]}{w(N+3)(N+4)} .
$$
For the one-marker ring $y-t=(J-1)B\ge N+7$,
and $y\ge 2N+8$. In particular
$$
 \left(1-\frac{1}{3(N+4)}\right)
 \frac{(N+7)(N+6)}{(N+3)(N+4)}
       > 1+\frac{1}{2N+10}\ge\frac{y+3}{y+2}.
$$
For the strict inequality one may replace the first
factor by $(N+3)/(N+4)$ and cancel. Thus $E(y)$
strictly exceeds (25) even at $J=2$. This handles
all layouts. Inverting the gapped complement at
fixed $L$ leaves $O_L(\epsilon^3)$ at the unscaled
energy, proving the packet claim.

The interval width $B\rho$ in the normalized price
is polynomial. Indeed (16) gives
$\rho\ge I_{t-1}/[2(t+3)]$ and the bound on $I_t$
gives $\rho\ge1/[24w(N+4)^3]$.

## Checks

Run `python3 both.py` here with NumPy, about six
seconds. The [script](both.py) checks the two rational
pairings, explores all one-head paths from 155 layouts
including shared guards, inverts the physical tape
matrices through six bits at both ends, and checks
both price endpoints exactly for $1\le N\le64$
through gap $y=3B-6$. [Output](both.txt).

Codex GPT-6, 2026-12-19. No independent review.
