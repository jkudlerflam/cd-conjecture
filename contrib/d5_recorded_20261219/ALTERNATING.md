# A five-state variant with one fewer reversible pair

**[Proved, fixed-ring reduction and leading band.]** The
following nearest-neighbour variant has the same selected
data operator for every even $n$ as [the original five
letters](README.md). It drops $WW\leftrightarrow BB$ and
uses exact signed projectors at two of the scales. There
is no need for a large asymmetry $z$ or a separate choice
of distance to singular mixing. The scales below still
represent a severe hierarchy.

## Bond

Let $P(p,q)=(|p\rangle+|q\rangle)(\langle p|+\langle q|)$,
$N_{CC}=N_{AA}+N_{AB}+N_{BA}+N_{BB}$.
Keep $Y$ at $z=1$, $v$ as before, and use
[the same low terms](SOURCE.md) with [the same
price](BAND.md). In place of the high terms take
$$
\begin{aligned}
 &U[N_{AB}+P(BW,WA)]+\sqrt{UM}(Y+\mathrm{h.c.})+M Y^\dagger Y\\
 &+T_0 P(AA,BB)+N N_{CC}\\
 &+\sqrt N (4\sqrt M|AA\rangle\langle WW|
                      +|BA\rangle\langle v|+\mathrm{h.c.})\\
 &+H N_{BW}+\sqrt{2tH}\,T(0W,BW)+2t N_{0W}\\
 &+M(5N_W-2N_{WW}-4N_{WB}-4N_{AW})+|v\rangle\langle v|.
\end{aligned}                                                   \tag{8}
$$
Use either successive limits $U,T_0,N,H,M\to\infty$ in
that order, or the following explicit, conservative schedule
at fixed $t$,
$$
     H=M^7,\qquad N=M^{20},\qquad T_0=M^{43},\qquad U=M^{92}.
$$
There are 38 distinct reversible pairs in the matrix units
of the [previous count](README.md), with the same diagonal
and site supports. There are six controls before specifying
the schedule, two after. The invariant magnitude ratio of
the $BW,WA$ and $A0,1B$ entries is $U$. The two considered
bonds have different errors at finite coefficients.

## Projection rules

Work on a fixed ring. Successive positive penalties restrict
to the intersection of the preceding kernels. The first two
say that amplitudes on words containing AB vanish, and words
related by either of
$$
             BW\leftrightarrow WA,\qquad AA\leftrightarrow BB
$$
have opposite amplitudes. Each connected component therefore
gives either one signed unit vector or zero, the latter if
it contains AB or there is an inconsistent cycle. The third
penalty also excludes all adjacent C's. The fourth excludes
BW and hence WA, giving exactly regular words. All penalties
have positive gaps above their respective kernels at fixed
length. The three square-root emissions have zero compression
at their own projection step because their images contain
AB, a CC, and BW respectively. The reverse input is absent
on each corresponding kernel.

After the first projection the $Y$ return eventually
compresses to regular words. The calculation is exactly
the [finite block of the first inverse](GATES.md) at $z=1$,
since the earlier parameter $h$ tended to zero there. The
new null vectors at this first step cause no pole for AB.
The fourth return is particularly simple. For $x0Wy$
on a regular word, $0W\to BW$ has a surviving image only
if $x$ is neither A nor B and $y\ne B$. Indeed the two
switched words must both be free of CC. In the allowed
case they are the complete component, with one BW on the
first word only. Projecting halves the squared amplitude
and the charge equally, giving the full return $2t$.
The other cases keep their full counterterm. This gives
$2tJ_\infty$ exactly.

## The middle return and destructive interference

Compute the third return after projection to the joint
signed subspace. We need only its eventual compression
to regular inputs and outputs. There is no possible triple
of C's on a component that survives. Without AB a triple
is AAA, BBA, BAA or BBB. Each is linked to a word with AB
by one or two pair switches. Thus the BA emission with
either exterior C gives zero. Without such a flank BA
is isolated and unswitched, canceling the full $v$ square
there. This is exactly the previous $L_1,G$ and AW pricing.

The newly emitted AA can move along the original W run by
$$
        AAW\longleftrightarrow BBW
           \longleftrightarrow BWA\longleftrightarrow WAA .
$$
If the run has a C flank, continuation to it creates a
triple. This kills the whole component. Otherwise, in a
run of length $k\ge2$ between bits the complete component
contains AA and BB at every one of $k-1$ pair positions
and BWA at every one of $k-2$ triple positions. Each
listed switch stays on this list because the other letters
are W's bounded by bits. Its signed vector has squared
norm $3k-4$. In this unnormalized vector the $N_{CC}$
form is $2(k-1)$ and the overlap with the emissions from
the input, in units $\sqrt M$, is
$4\sum_{i=0}^{k-2}(-1)^i$. Only replacement of the AA at
a pair position by WW can return to regularity. Thus the
total gain in units $M$ is
$$
  {8\over k-1}\ \text{for even }k,\qquad 0\ \text{for odd }k.
$$
For an all-W ring the periodic list gives an inconsistent
cycle at odd size or a vanishing alternating sum at even
size. These results include distinct emission positions
that can return at each other's bonds. Reversing the
relative sign in $P(AA,BB)$ would instead give $8(k-1)$
between bits, making long bare runs energetically favourable.

We have recovered the entire [regular Hamiltonian](README.md#what-the-high-scales-give)
with $J_\infty$ and $R$ at $z=1$, except that for even
$k\ge4$ between bits the bare run price $3k+2$ is lowered
by $8/(k-1)$. This remains above one. The kernel, all
first costs, both wrong-bit pairs, and the singleton cost
used in the order-one gap estimate are unchanged. Therefore
the [source proof](SOURCE.md) and [selection and mode
proof](BAND.md) go through in full.

## Simultaneous error estimate

At fixed $t,L$ use bounded real thresholds. In a step with
penalty $p$, square-root emission of norm $O(\sqrt{p m})$
and all remaining terms $O(q)$, for $q\ge m$ the error
in keeping just the compressed lower terms and the leading
emission return is
$$
 O_{L,t}\big(q^2/p+q\sqrt{m/p}\big).
$$
Indeed the cross and lower-term returns obey these bounds
directly. The relative inverse error from all subleading
terms is $O(\sqrt{m/p}+q/p)$, multiplied by $O(m)$ between
the two leading endpoints. With no emission use just
$q^2/p$. Apply this successively at
$(p,m,q)=(U,M,T_0),(T_0,0,N),(N,M,H),(H,1,M)$.
The leading return norm is $O(m)$, and prior small errors
can be retained with the other lower terms or bounded by
opposite scalar shifts. The displayed powers give at most
$O_{L,t}(M^{-5/2})$ at every step. Inertia at the thresholds
and (7) then give the same ordered energy comparison as
for the successive limits. This argument does not bound
the gaps of the intermediate projections uniformly in $L$.

[Component check](alternating.py), run `python3 alternating.py`
with NumPy here, about three seconds. The [output](alternating.txt)
compares both returns with all trigger amplitudes set to one
for BA, over regular necklaces through length eight. It also
checks isolated runs with all guard counts through length 16
and all-W circles. Codex (GPT-6), 2026-12-19. No independent
review.

A [joint high-block estimate](POWERS.md) reduces the
largest exponent from 92 to 10 for the same bond.
For finite couplings chosen independently of ring length see
[the uniform high rotation](ALTERNATING_LOCAL.md). The long
blocks use local cancellation between adjacent emissions.
The [uniform polynomial schedules](UNIFORM_POWERS.md) further
reduce the exponent to $17/2$ or below with quantitative
thermodynamic error estimates.
