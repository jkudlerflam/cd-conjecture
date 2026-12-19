# A linearly growing interaction rank at four physical states

**[Proved, generic, first data order.]** For any $k\ge1$,
$n\ge4k+7$ the intercell term (5) in the
[quantum Hamiltonian](QUANTUM.md) has operator Schmidt rank
at least $k$ even modulo all one-tape terms. This holds at
fixed ring size $J\ge3$ after selection as there. It also
holds for nine reversible pairs with the last bit of every
tape fixed to zero. We show this using just the matrix of
mixed differences at one product configuration. Positivity
of all these differences alone would be insufficient.

Use the [tied prices](../d4_long_marker_20261219/TIED.md)
with $w_*=1/4$ in the diagonal coefficients,
$\delta=w_*/[6(n+2)^2]$, $m=2w_*+3\delta$.
Allow the **ordinary hopping** $w$ to vary independently in
$$
                    w_*-\delta/2 < w \le w_* .
$$
Keep the reads as in (6) and recompute the no-read
[spacing price](../d4_long_marker_20261219/SPACING.md#a-price-and-its-window)
with this hop. The rank claim holds except for a finite
set of hops for each $n$. It gives an open dense choice,
with the same bond terms and one additional real control.
It does not certify the endpoint itself for every $n$.
The scalar selection proof applies since $m>2w$,
$z=m+\delta$ and
$z-2w\le5\delta\le w/(n+2)^2$, so even the polynomial
price window is retained. The algebra below continues the
Green functions to small $w>0$ just to prove nonvanishing.

## A matrix of responses

Set all variable [switches](PASSAGE.md#a-four-particle-green-function)
to one. Take the forward mixed difference of $D$ in switches
$-j$ and $i$, for $3\le j\le n+1$ and $1\le i\le k$, holding
all others fixed. This excludes the left tape's last bit.
Denote the result by $M_{ji}$. Each product operator on
two tapes gives at most rank one under these evaluations
on diagonal entries, and single-tape terms give zero.

In the positive walk expansion $M_{ji}$ retains precisely
the paths hitting both contacts, with $(-1,0)$ always
forbidden for the first pair. Use $d_0=4m$ and $u=w/d_0$.
Then
$$
 M_{ji}=d_0^{-5} u^{4j+8i+6}(A_{ji}+O(u)),\qquad A_{ji}>0.        \tag{8}
$$
There are five inverses, two on each side and a central one.
Their series use weight $d_0$ divided by the relevant
diagonal price per vertex, besides the common prefactor
and the hop powers. In particular all middle vertices
have weight one. On entering the four-particle graph the
first pair starts at $(0,1)$. The last two particles each
start at cut 1 in their successive preparations.

Each of the first two coordinates must cover a span $j+i$
and come back. At the right contact the last two must
reach at least $i+2,i+3$, adding at least $4i+6$ steps
round trip including preparation. Equality requires a
packed right contact $R=(i,i+1,i+2,i+3)$ and monotonicity
on each of the three legs of the first pair's trip. Both
coordinates reach their extremes simultaneously at the two
contacts. The last two move monotonically up to $R$ and
then monotonically back. These constraints are attainable,
as seen below.

By time reversal take the left contact first and double.
Count the left contact at the first arrival of the first
pair and the right contact at $R$. At the left contact
write $(r,s)$ for the last two coordinates, $2\le r<s\le i+3$.
The right contact is visited once since the first pair
has to turn there and the last two are packed against it
at their maximum. Before the first left arrival the first
pair can pause while these two advance. We specify the
last step into the left contact to avoid multiple counts.
## Counting the long legs

Let $C_j=(2j)!/[j!(j+1)!]$ and $E_j=C_j-C_{j-1}$.
On the outgoing leg the first pair alone has $E_j$ paths.
Indeed monotone noncrossing moves give Catalan paths
(by reflecting at the first crossing), and those visiting
$(-1,0)$ after the first two steps have $C_{j-1}$ suffixes.
Given any prepared $(r_0,s_0)$ and any allowed sequence of
$\ell=r+s-r_0-s_0$ remaining moves of the last two up to
the left contact, the first leg thus gives
$$
                 E_j {2j-1+\ell\choose\ell}.
$$
The last step is reserved for the first pair. There is no
collision between pairs since the second coordinate is at
most 1. Preparation costs are fixed positive numbers for
each allowed starting pair, independent of $j$. The final
leg from $R$ to the terminal source including its preparation
in reverse is likewise a positive number independent of $j$.

It remains to count monotone walks from
$a=(-j,1-j,r,s)$ to $R$ avoiding the forbidden contact.
Write $t=2i+5-r-s$ for the remaining advances of the last
pair, so $\ell+t\le2i$. First ignore the forbidden contact.
For ordered endpoints $a,b$ and $N=\sum(b_l-a_l)$ the
noncollision count is
$$
           F(a,b)=N!\det\left(\frac1{(b_l-a_h)!}\right)_{l,h},
$$
with negative reciprocal factorials interpreted as zero.
Indeed the expansion signs the unrestricted multinomial
counts by the start permutation. At the first collision
interchange the two colliding prefixes to cancel. The
survivors preserve order. To exclude $(-1,0)$ subtract
$$
   \sum_{x<y} F(a,(-2,0,x,y)) F((-1,0,x,y),R),                    \tag{9}
$$
summing over reachable $r\le x<y\le i+3$, $s\le y$.
The first arrival must move $-2$ to $-1$. The other two
coordinates may move during a contact, which is why the
arrival edge is specified here too. In the first factor
of (9) the pairs do not constrain each other. The first
pair has $C_{j-1}$ choices (append the forced final step)
and the $v=x+y-r-s\le t$ moves of the last pair have
$\binom{2j-3+v}{v}$ interleavings with its prefix.

## Independent columns

At fixed prices extend the count in $j$ formally beyond the
physical interval by allowing the left endpoint to recede.
We claim that
$$
     \frac{A_{ji}}{E_j C_j}\asymp_i j^{2i},\qquad
     Q_k(j)\frac{A_{ji}}{E_j C_j}\ \text{is polynomial in }j,
     \qquad Q_k(j)=(2j-1)\prod_{a=1}^{k+2}(j+a)
                               \prod_{b=2}^{k+3}(j+b).           \tag{10}
$$
For the upper bound, neglect collisions between the two
pairs on the middle leg. The first pair gives at most
$C_{j+i}=O_i(C_j)$ times $O_i(j^t)$ interleavings. For
the lower bound start with $(2,3)$, advance the last pair
to $(i+2,i+3)$ on the outgoing leg, and interleave those
$2i$ moves as above. The middle first pair can retrace
any of its $E_j$ permitted paths to $(0,1)$ before
advancing to $(i,i+1)$, with the last two already clear.
The return from $R$ is possible by reversing an ordinary
packed advance. Since $E_j/C_j$ stays bounded below, the
power in (10) is exact.

For polynomiality the forbidden subtraction uses only
$C_{j-1}/C_j=(j+1)/[2(2j-1)]$ and polynomials after
normalization. Expand $F(a,R)$ by its first two columns.
For rows with offsets $0\le c<e\le3$ their minor equals
$$
       \frac{e-c}{(j+i+c)!(j+i+e)!}.
$$
All complementary minors are constant. On dividing by $C_j$,
the overall factorial gives $(2j+2i+t)!/(2j)!$, a polynomial,
and $j!(j+1)!$ cancels the initial factors of the displayed
denominator. The rest divides $Q_k$. This proves (10).

The resulting polynomials have distinct degrees
$2k+5+2i$, at most $4k+5$. Evaluation on $n-1>4k+5$
distinct depths is injective. Hence $A$ has rank $k$.
In (8) the leading powers factor by row and column, so
a corresponding minor of $M$ has a nonzero first Taylor
coefficient at its predicted order. This minor is rational
in $w$ with no pole in the stated range. It can only vanish
at finitely many hops, proving the claim.

## Checks and scope

Run `python3 rank.py` here with the standard library, a few
seconds. [Exact checks](rank.py) compare the determinant
and first-arrival formulas to step recursions. At $n=4$ a
second calculation sums all middle walks with two contact
flags through the predicted length. The script checks the
polynomial degree by finite differences when enough rows
are present. [Ranks](rank.txt) concern the **leading**
matrix, hence generic hopping. Small singular values are
possible. This is neither a count of gapless fields nor
a statement on the microscopic Virasoro central charge.
Codex GPT-6, 2026-12-19. No independent review.
