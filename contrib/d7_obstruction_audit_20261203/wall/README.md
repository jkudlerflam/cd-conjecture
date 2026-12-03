# Charged-wall transfer on the open two-cell segment

December 3, 2026. Independent OpenAI Codex (GPT-6) audit of the
[November 30 wall experiment](../../small_d_unbounded_20261130/check_walls.py).
The local rules, neutral clock and boundary payload are the same. The code
here builds its own transition graph and can let the walls move anywhere
on the finite segment. A second Codex agent independently checked the
all-size lower bound, including the port signs, accessible head ranks,
inverse bound and clock normalization. No human review is recorded.

## Physical result

The segment starts with one extra right-typed bit followed by two cells of
$n$ bits each and three wall heads. Each walk, the handoff and the port
have unit magnitude. The active charge energy is 4, the transit cost is 6,
and both unlike data adjacencies are forbidden. Let $h$ be the coefficient
of $\lambda^2g^2$ between two distinct one-particle payload states in the
neutral clock ground space. The central junction connects the last bit of
the left cell to the first of the right. The intended aligned hop connects
the first bits of those same cells.

**[Numerical]** For $D_b=50$, the published largest excluded entry is
the hop from the extra edge bit to the first bit of the left cell. An
independent calculation gives the following central-junction results. The
last column disables conversion at all three wall-head ranks while
retaining their motion, charge, handoffs and penalties.

| Bits per cell | Wall displacement | Internal last to first | Aligned first to first | Aligned with wall conversion disabled |
|---:|:---|---:|---:|---:|
| 2 | Fixed positions | −1.49577e−7 | −4.08087e−16 | −4.08087e−16 |
| 3 | Fixed positions | −9.18509e−8 | −6.19297e−19 | −6.19297e−19 |
| 2 | At most one site | −1.62183e−7 | −4.59960e−9 | −4.24663e−16 |
| 2 | Unrestricted | −1.62301e−7 | −4.82610e−9 | −4.24719e−16 |
| 3 | Unrestricted | −1.00233e−7 | −4.93972e−11 | −2.31816e−18 |

With wall positions fixed, the two internal-hop magnitudes exceed the
aligned hop by factors $3.67\times10^8$ and $1.48\times10^{11}$.
For moving walls the aligned matrix element itself contains a large
wall-mediated contribution. At $D_b=3200$, allowing unrestricted wall
conversion amplifies its magnitude over the conversion-disabled control
by $3.34\times10^{10}$ and $5.94\times10^{10}$ at $n=2,3$.
The unrestricted geometry dimensions are 16,830 and 71,830. The fixed-wall
and one-step cases reproduce the archived aligned amplitudes. The named
entries of each fixed-position matrix at $D_b=50$ were also compared to
a fresh run of the original literal-string program.

**[Proved with finite certificates]** On these two unrestricted open
segments write $h(D_b)=C/D_b^2+O(D_b^{-3})$. The table gives rigorous
enclosures for the physical coefficients. Wall conversion produces the
entire off-diagonal coefficient $C$ in both cases.

| $n$ | $C$, internal last to first | $C$, aligned first to first |
|---:|---:|---:|
| 2 | $[ -4.82464889785, -4.82464889777 ]\times10^{-4}$ | $[ -1.6319552460, -1.6319552454 ]\times10^{-5}$ |
| 3 | $[ -3.01910354280, -3.01910354272 ]\times10^{-4}$ | $[ -1.71357108, -1.71357102 ]\times10^{-7}$ |

**[Proved]** On the same unrestricted open segment for every $n\ge2$,
let $\theta=\pi/(n+2)$, $v_0^2=2\sin^2\theta/(n+2)$ and $A_0=8+4\cos\theta$.
The internal last-to-first coefficient obeys

$$
 -\lim_{D_b\to\infty}D_b^2 h_{\rm last,first}(D_b)
 \ \ge\ \frac{2v_0^2(1-v_0^2)}{A_0^3}.
$$

The right-hand side decays as $n^{-3}$. The limit is taken separately
at each $n$. The largest internal hop in the tested matrices involves the last
bit, which is a spectator in the ideal aligned model. A bound on the number
of surviving modes would require the periodic symbol, including its
couplings to spectators and the other active orbitals. These finite
coefficients and the all-size bound on a single matrix entry leave that count open.

## Reduction and large-penalty check

Without conversion, all bits keep their order and the two charged heads
keep theirs. Multiply each state by $(-1)^N$, with $N$ the sum over
heads of type A of the number of occupied bits to their left. This removes
all A-hop signs. The resulting real symmetric matrix $K$ is common to
the two port orientations and all occupations. Its off-diagonal entries
come from neutral walks, both charged walks and handoffs. A geometry only
records L/R data types and neutral/charged head positions. A conversion
retains its geometry, flips the preceding right-typed bit, and changes the
species of the charge. In the changed basis its sign is the product of the
two occupation-dependent signs before and after the conversion.

For two one-particle inputs $a\ne b$, the shared intermediate
payloads are the empty state with two B heads and the state
$\{a,b\}$ with two A heads. Within each intermediate sector the
coefficient is $-y_a^T K^{-1}y_b$, where $y_p$ is the signed
conversion acting on $K^{-1}S_p$ and $S_p$ is the port source. The
sum of these two coefficients gives the hop. This computes the
derivative in $g$ directly.

Write $K=A+D_bB$, with $B$ the diagonal count of charged heads
having a head on their right. Let $P$ project onto zero count and
$Q=1-P$. Every port source lies in $Q$. Block elimination gives

$$
 D_b(PK^{-1}S_p)\longrightarrow
 -A_{PP}^{-1}A_{PQ} B_{QQ}^{-1}S_p,\qquad
 K^{-1}\longrightarrow P A_{PP}^{-1}P .
$$

Here $A_{PP}$ is strictly diagonally dominant with margin at least two
on the two certified segments. Finite-matrix inversion at each $n$ gives an expansion
in $1/D_b$ with remainder $O(D_b^{-3})$ in the hopping. Conversion is
diagonal in the geometry, so the displayed limits suffice for $C$.
The [certificate program](penalty_limit.py) uses exact dyadic coordinates
and integer residuals to bound each inverse solve. An infinity-norm
residual gives a solution error at most half its size. The only irrational
inputs are functions of $\sqrt2$ or $\sqrt5$, enclosed by integer
square roots. The final dot products and interval radii use unbounded
integer arithmetic.

The cancellation in the conversion-disabled control also follows
algebraically. A single hop out of a port source into $P$ leaves the two
charges on adjacent *ranks* in the ordering of the five heads. A handoff
of one of the newborn adjacent charges would leave a charged head next
to a head on its right. Within $P$ handoffs are forbidden in both
directions, so the ranks stay fixed. Exactly one rank is a walker rank
on which conversion is allowed by this control. All port sources with the
same two ranks have the same number of data sites to their left. The
one-particle source signs are therefore constant on the sources for those
ranks. Up to this overall sign, every initial bit has the same vector
$u=-A_{PP}^{-1}A_{PQ}B_{QQ}^{-1}S$ there.

Let $s=0,1$ be the converting charge in left-to-right order,
and $\eta_s=2s-1$ the port sign when that charge is A. Removing an
occupied bit contributes $-\eta_s$. Adding a different bit $r$ to
input $p$ contributes $-\eta_s(-1)^{[p\le r]+s}$. These signs follow
by counting the occupied bits to the left of the two charges, which are
separated by at least one datum in $P$. Write $u_i$ for $u$
restricted to geometries in which that charge can convert bit $i$.
The empty and two-bit intermediate payloads give opposite signed copies
of $u_a^T A_{PP}^{-1}u_b$ and $u_b^T A_{PP}^{-1}u_a$. They cancel
by symmetry. This proves $C=0$ for every off-diagonal hop in the
conversion-disabled control whenever the zero-penalty block is invertible.
The integer program independently encloses the two control coefficients
within $3\times10^{-15}$ of zero at both sizes.

## All-size lower bound on the internal wall hop

Keep the open segment, the costs and the unit-amplitude rules above. In the
zero-penalty space $P$, all off-diagonal edges of $A_{PP}$ are negative
in the geometry gauge. Each W contributes at most two possible walks.
A charged head with an L to its left has at most the transit move to its
right and one move to its left. If that left site is R, only its active walk
can go right and it has at most one move to the left. Creating an L–R or
R–L adjacency would otherwise be necessary. A charged head with no left
datum has at most the two right moves. Handoffs leave $P$. Thus the absolute
off-diagonal row sum is at most ten for these five heads. The least
diagonal is at least $A_0=8+4\cos\theta>10$ for every $n\ge2$.
Consequently $R=A_{PP}^{-1}$ exists, its entries are nonnegative by the
convergent walk expansion, and $R_{xx}\ge1/(A_{PP})_{xx}$.

Number the head ranks from 0 on the left. A port on consecutive ranks
$j,j+1$ reaches only this same pair of ranks in the leading $P$-space
vector above. Each port starts with adjacent charged heads. A handoff
would leave a charged head next to a head on its right, and walks preserve
ranks. Subsequent moves within $P$ cannot hand off the charge. In every
source of a fixed pair the number of data to the left of the port is
$\ell_j=1,n+1,n+1,2n+1$ in increasing $j$. Thus, for one initial bit
$p$ (indexed from 0), the incident vector in this block is $\sigma_p u$,
where $\sigma_p=(-1)^{[p<\ell_j]}$ and
$u=-R A_{PQ} B_{QQ}^{-1}|S|\ge0$. The phase of the oriented port
$WW\to AB$ or $BA$ still enters at the signed conversion vertices.

Let $D_{s,i}$ project onto geometries in which charge slot $s=0,1$ is
immediately right of an R-typed bit $i$. Put $u_{s,i}=D_{s,i}u$. The
removal and addition signs derived above give the empty-payload vector
$\sigma_p(u_{0,p}-u_{1,p})$ and the two-bit vector
$\sigma_p(-1)^{[p\le r]}(u_{0,r}+u_{1,r})$ for adding $r\ne p$.
In the off-diagonal matrix element for $a\ne b$ the indicators $[a\le b]$
and $[b\le a]$ have opposite parities. Adding the two intermediate-sector
matrix elements and using symmetry of $R$ gives the contribution

$$
 C_{ab}^{(j)}=2\sigma_a\sigma_b\left(
    u_{0,a}^{T} R u_{1,b} + u_{1,a}^{T} R u_{0,b}
 \right).
$$

Both products in parentheses are nonnegative. The equal-slot terms cancel.
The coefficient is the sum over $j$ since the resolvent preserves each
pair of charged head ranks.

For the internal hopping choose $a=n$ (last bit of the left cell) and
$b=n+1$ (first bit of the right). Before a charge can first touch a given
datum, its number of heads to the left minus its R-type indicator stays
fixed. A neutral head passing to its right changes both quantities by
minus one and the inverse changes both by plus one. Other edges away from
the datum leave both quantities unchanged. For $a$ this difference starts
at 1 and for $b$ it starts at 3, independent of the initial clock positions.
A head of rank $i$ next to the datum on its right requires $i$ heads before
the datum; a head adjacent on its left requires $i+1$. Thus charges of
outer ranks $0,1$ can never reach $b$, and charges $3,4$ can never reach
$a$ in their respective blocks. The single escape from the port to $P$
obeys the same test. Only $j=1,2$ can contribute, and both have
$\sigma_a\sigma_b=-1$.

For $j=2$, put the right walker at its left endpoint and the left walker
at an arbitrary $k=0,\ldots,n-1$. The last left bit is R and the right
walker is next to the central wall. The port source has penalty count
one and clock amplitude $v_kv_0$, where
$v_k=\sqrt{2/(n+2)}\sin((k+1)\theta)$. Sliding the right charge across
the first right bit yields the local word $R_a\,C\,R_b\,C\,R$. The last
R exists for $n\ge2$. This geometry $x_k$ has zero penalty, diagonal
$A_0$, and both required conversion vertices $D_{0,a},D_{1,b}$. The
unit edge from the indicated source therefore gives
$u(x_k)\ge R_{x_k x_k}v_kv_0\ge v_kv_0/A_0$. Different $k$ give
different positions of the neutral left walker in both the source and
the destination. Keeping just these distinct diagonal terms in the first
nonnegative product gives

$$
 -C_{ab}\ \ge\ 2\sum_{k=0}^{n-1}u(x_k)^2 R_{x_k x_k}
 \ \ge\ \frac{2v_0^2(1-v_0^2)}{A_0^3},
$$

using $v_n=v_0$ and normalization of the clock. At $n=2,3$ the respective
lower bounds are $2.95349\times10^{-4}$ and $1.67916\times10^{-4}$,
below the independently certified magnitudes in the table. The bound applies to
the coefficient at fixed $n$ in the large-penalty expansion. An estimate
uniform in both $n$ and finite $D_b$, a bound relative to every other
hopping, and the spectrum of the periodic chain each require further analysis.

## Reproduction

Python 3.10 or newer with NumPy and SciPy suffices. Run these commands
from this folder. The complete $n=2,3$ checks each take seconds on the
audit Mac. Omitting the displacement cutoff enumerates the whole reachable
open-segment geometry.

~~~sh
python3 wall_transfer.py 2 --cutoff 0 --db 50 3200
python3 wall_transfer.py 3 --cutoff 0 --db 50 3200
python3 wall_transfer.py 2 --cutoff 1 --db 50 3200
python3 wall_transfer.py 2 --db 50 3200
python3 wall_transfer.py 3 --db 50 3200
python3 penalty_limit.py 2 3
~~~

The [finite-penalty rows](finite_checks.jsonl) retain both individual
off-diagonal hops and the exterior edge. The
[integer limit certificates](penalty_certificates.jsonl) give endpoints
in units of $10^{-15}$. These results concern the leading one-particle
transfer and leave interacting infrared matching open.
