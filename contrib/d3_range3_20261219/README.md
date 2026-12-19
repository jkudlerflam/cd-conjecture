# Three-state spacing with a signed walker on three sites

## Result

**[Proved, finite-ring selection]** For every $n\ge1$ a Hermitian
one-site translation-invariant chain on **three physical states**
with terms on **three consecutive sites** selects arbitrary
payloads of $n$ bits. On every sufficiently long fixed ring
of length $L=(n+5)J$, in the limit below, its lowest
$(n+5)2^{nJ}$ states converge as a subspace to the translates
and all data choices in
$$
                  CC\,10\,b_1\cdots b_n\,0.
$$
No sector is imposed. A single C traverses a tape with opposite
phases for the two data letters. Two adjacent C's make the
static marker at leading order. The spacing cost first appears
at order $t^2$. The return is then scalar on the selected data.
Intercell readout and a growing central charge remain open.
Compare the [five-state nearest-neighbour selector](../d5_guard_20261219/README.md)
and the [four-state three-site chain](../d4_range3_20261219/README.md)
with a leading free band.

**[Proved, fixed-coupling marker order]** The [uniform argument](ORDER.md)
gives a physical Bragg peak with the same period and a positive
incompatible-length cost, with polynomial control scales in $n$
on the near-threshold schedule.

## Physical Hamiltonian

The alphabet is $0,1,C$. Use cyclic counts and set
$$
 Q=N_{CCC}+N_{CC0}+N_{1CC},\qquad h=N_C-2N_{CC},\qquad
 H=t^{-2}Q+a h+J_s+t V+t^2\nu N_{CC}.
$$
Choose $a>2$, for example $3$ or $2+n^{-2}$, and take $t>0$
to zero at fixed $n,L$. Sum the following directed transitions
and their adjoints at all starts.

| Term | Transition | Amplitude |
|---|---|---:|
| $J_s$ | $C b\to b C$, $b=0,1$ | $-(-1)^b(1-c_L-c_R)$ |
| $V$ | $C10\to C1C$ | $1$ |

Here $c_L,c_R$ count whether the sites immediately outside
the pair carry C. Use the sum of two spectator factors
$1/2-c_L$ and $1/2-c_R$. This is a three-site term. In this
basis with counts assigned to the beginning of the triple,
[the literal matrix](model.py) has ten nonzero diagonal entries
and thirteen reversible pairs at generic parameters. With the
walk scale fixed the real controls are $a,t,\nu$ before selection.
In the count expansion the coefficients of $N_C$ and $N_{CC}$
are $a$ and $-2a+t^2\nu$. Even on the full ring the magnitudes
of a free walk and an isolated source transition have ratio
$1/t$, invariant under adding constants and telescoping changes.
The penalty adds a larger scale.

For $m\ge0$ put $G_0=0$, $G_{m+1}=1/(a-G_m)$. Choose
$$
 r=\tfrac12(G_{n+2}-G_n),\qquad
 \sigma=G_{n+1}-G_n-r,\qquad
 \nu=G_{n+1}-(n+5)r.                                           \tag{1}
$$

## Selection proof

On $P=\{Q=0\}$ every C run is a singleton or a dimer. A dimer
has a 0 immediately before and a 1 immediately after. Two dimers
therefore have at least two intervening bits in the absence of
singletons. On $P$, $h$ counts the singletons. The walk vanishes
if exactly one exterior neighbour is C. With two exterior C's
the walk would send $CCbC$ to $CbCC$, requiring respectively
$b=1$ and $b=0$ by the guard rules. This gives no entry of the
compression. Every remaining walk moves a singleton and leaves
the dimers fixed, with at most two walks per singleton. Thus
$K=P(a h+J_s)P\ge(a-2)h$ there by row sums. Its kernel $P_0$
consists of the all-data ring and all the above guarded dimer
patterns without singletons. On these patterns $J_s$ vanishes
even without compression, since no two dimers can share a
single guard.

At fixed $L$ eliminate $1-P$ in a bounded spectral window.
Its inverse has norm $O_L(t^2)$. The new terms on $P$ cost
$O_L(t^2)$, but any endpoint in $P_0$ gains one further $t$
because it couples out only by $tV$. Next eliminate $P-P_0$
near zero using its positive gap. The source has no matrix
element within $P_0$. Thus the first operator on $P_0$ after
division by $t^2$ is
$$
                   P_0(\nu N_{CC}-V P K^+P V)P_0 ,             \tag{2}
$$
where $K^+$ is the inverse on the positive part. The remaining
error after division tends to zero in norm at fixed length.
In particular a finite upper bound depending on $L$ for any
negative values of $a h$ outside $P$ is harmless.

Consider an intervening word of $k$ bits between consecutive
dimers. The word starts with 1 and ends in 0. A source reaching
$P$ exists exactly when $k\ge3$ and the second bit is 0.
For $k=2$ it would make a longer C run. In the allowed case,
$$
  CC\,10\,x\,0\,CC\ \longrightarrow\ CC\,1 C\,x\,0\,CC ,
       \qquad |x|=k-3 .
$$
The inserted C can occupy all $k-2$ cuts of the ordered word $x$.
It cannot cross either guard. Only the left endpoint allows
a source reversal into $P_0$. At the right endpoint the separating
bit is 0, ruling out removal through the next dimer. Different
injected paths are disjoint, including when there is only one
dimer on the ring. Multiplying the walker at a cut by the
parity of its crossed bits removes the walk signs. The inverse
at the source endpoint of $aI-\operatorname{Adj}(\mathrm{path}_{k-2})$
is $G_{k-2}$ by Schur recursion. Hence (2) is diagonal and gives
$\nu-G_{k-2}$ on each emitting gap and $\nu$ otherwise.

The increments of $G_m$ are positive and strictly decreasing since
the recursion increases to the smaller fixed point below one
and has derivative strictly below one throughout that interval.
Thus $r>\sigma>0$ and
$$
 \nu-G_{k-2}+(k+2)r\ \ge\ \sigma|k-(n+3)|,\qquad k\ge2 .
$$
A non-emitting gap at the right length loses $G_{n+1}$ as
well. The all-data ring is above the supporting energy $-rL$
by $rL$. These estimates show a strict gap at order $t^2$
to every other pattern. The two block eliminations give vanishing
components outside $P_0$ and the separated eigenprojector of
(2) gives the claimed packet convergence.

## Price window

Changing $\nu$ by $\delta$ replaces $r$ in the supporting line
by $r-\delta/(n+5)$. For $|\delta|\le(n+5)\sigma/2$
the same selection holds with at least half the slack.
At $a=3$ the width decreases exponentially. At $a=2+n^{-2}$
write $a=2\cosh z$ so that $nz\to1$. The recursion gives
$$
 G_m=\frac{\sinh(mz)}{\sinh((m+1)z)},\quad
 G_m-G_{m-1}=\frac{\sinh^2 z}{\sinh(mz)\sinh((m+1)z)}.
$$
Hence $n^2 r\to 1/\sinh^2(1)$ and
$n^3\sigma\to\cosh(1)/\sinh^3(1)$. The price window has
width $\Theta(n^{-2})$. This statement concerns the marker
price in the leading coefficient. It does not give an
$n$-uniform choice of the perturbation $t$.

## Reproduction and provenance

Codex (GPT-6), 2026-12-19. Analytic proof and finite checks,
no independent review. Run `python3 check.py` here with NumPy
(under one second). [The check](check.py) reads the literal
matrix components, sums spectator contributions before projection,
and tests 15,492 low columns on rings of lengths 5 through 9
and all 225 ordered pairs of guarded gaps of lengths 2 through
5. It follows each launched path and verifies every return to
neutrality. The rational spacing tests include all $1\le n\le40$
at $a=3$ and the near-threshold schedule to 128.
[Recorded output](checks.txt).
