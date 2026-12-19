# A volume-independent comparison through the first data order

**[Proved.]** Fix $n\ge3$, $B=n+6$. Use the physical
[tied bond](../d4_long_marker_20261219/TIED.md) with
the [signed release](README.md), $h=\epsilon H$ for
fixed $H\ge0$, $l=0$, and **no reads when computing the
spacing price** $\nu$. Take $w=1/4$, or the [nearby
ordinary hop](RANK.md) with stack prices unchanged.
Use any fixed price in the specified closed interval.
Write $\kappa'$ for the adjusted supporting slope.
The upper and weak scales here are finite. Assume
$$
       \eta=t^{-1}+t^2/\sqrt U=O(\epsilon^8)
$$
at small $\epsilon>0$, for example $t=\epsilon^{-8}$,
$U=t^6$. This is a severe hierarchy. Constants may
depend on the fixed member and the implied constant.

A good cell occupies an interval $1AAAA1$ followed by
$n$ arbitrary bits, with the next $1AAAA1$ in place
immediately afterwards. Record all carrier positions
and species, and the values of bits adjacent to carriers.
The cells so detected are disjoint and the payloads are
free in that record. Put $m_0$ equal to the number of
uncovered sites. Let $T^{\rm cut}$ keep the [one-tape
terms (7)](QUANTUM.md) of all good cells and the
[interaction (5)](PASSAGE.md) on consecutive good cells.
It acts blockwise in this record and by identity on
any extra free bits. On a perfect origin it is (6),
denoted by $T_J$.

There are real constants $a_4,a_6$ independent of length
and a bounded-depth local circuit with gates $I+O(\epsilon)$,
giving on all sufficiently large compatible rings $L=BJ$
$$
\begin{aligned}
 a &= -B\kappa'\epsilon^2+a_4\epsilon^4+a_6\epsilon^6,\\
 \widetilde H &\ge Ja+\epsilon^6 T^{\rm cut}
                +c\epsilon^2 m_0-C\epsilon^8 L,\\
 \big\|P_*\widetilde H P_*-
          \bigoplus_{b=1}^B(Ja+\epsilon^6 T_J)\big\|_{P_*}
                &\le C\epsilon^8 L.                            \tag{12}
\end{aligned}
$$
Here $P_*$ is the span of **all** perfect origins in
the circuit basis. The first inequality is on the full
four-state Hilbert space. No gap of $T_J$ is assumed.

## Upper reduction and the first gate

Use the [tied local reduction](../d4_long_marker_20261219/TIED.md#uniform-local-bounds)
and the [finite proof](../d4_long_marker_20261219/FINITE.md#prices-before-release).
Write $H_0$ for its bounded short-stack and singleton
prices and lifted ordinary hops, with the reads now zero.
Write $V$ for the lifted signed release and the right
read with strength $H$. Apart from the upper payments
the part to expand is
$$
         A=H_0+\epsilon V+\epsilon^2\nu(N_C-N_{AA}).
$$
This use of the earlier proof requires the following checks.

* The ordinary walk costs at most $2w$ per singleton.
  The scaled read and new signed transition have bounded
  coefficients in $V$. Deleting entries failing the local
  pairs or triples at either endpoint costs $O(t^{-1})$
  times identity and nearby upper prices as before.
  The read is restricted to singletons. The extra signed
  transition only acts internally on legal words, by the
  [guard test](README.md#what-the-added-hop-does).
* The upper errors are $O(\eta)$ per site plus $O(\eta)$
  of nearby high prices. Retain the positive local terms
  paying the high flags and long edges separately. Any
  subsequent substitution below preserves every such
  flag, so their positive shares persist and their absolute
  bounds remain local after conjugation. Their compression
  to perfect inputs vanishes by the absolute bound.
* In the no-high-flag, no-long-edge subspace $H_0$ has
  kernel $P$ of all marker layouts including arbitrary
  spacings and the no-carrier layout. On its complement
  $Q$ there it is bounded below by a positive constant
  by the singleton and short-stack payments. These
  subspaces are used only for the coefficient identities.

Make the [first bounded-gap rotation](../d4_long_marker_20261219/FINITE.md#a-finite-rotation-for-bounded-gaps)
with zero reads in the inverse, using the same large fixed
cutoff. All first-order sources on $P$ are unchanged.
The second coefficient on $P$ still gives (30) for short
gaps, since the extra terms of $V$ annihilate $P$.
The order-one residual at far markers has exactly the same
payment by a fixed small fraction of the three-run price
and a bounded $\epsilon^2$ share per far marker. With
the bulk shift $+\epsilon^2\kappa' L$ reserve the
[long and short gap payments](../d4_long_marker_20261219/FINITE.md#long-gaps-and-the-spacing-price)
through this order. In particular these give positive
shares of the following prices:
1. order one on coarse defects (carriers outside guarded
   four-runs and upper failures), besides the high prices,
2. order $\epsilon^2$ on sites outside clean intervals of
   marker-start distance $B$.

Together these also pay $\epsilon^2 m_0$ up to constants.
Indeed a fixed neighbourhood of zero prices agrees after
trimming with a perfect word. The extra tests for a good
cell and its next guard fit inside such a neighbourhood.
We have not yet estimated the second-order entries with
a coarse defect at an endpoint or any higher returns.
## Two more rotations of bounded range

After the first gate layer, and successively for $j=2,3$,
take the current coefficient $A'_j$ of $\epsilon^j$. It
is a sum of bounded-range terms by the bounded-depth
product expansion. Cancel $Q A'_j P_*$ by gates
$\exp(\epsilon^j S)$ with anti-Hermitian generators.
For each local summand $R$ prescribe the forward part
on perfect inputs as
$$
               X_R P_*=- (Q H_0 Q)^{-1} Q R P_* ,
$$
where the inverse acts in $Q$. The generator is the
local extension of $X_R-X_R^\dagger$. Its contribution
at degree $j$ is $[H_0,S]$. The order-two rotation
preserves the order-two compression to all of $P$.

For locality, on a perfect input put intact four-runs
strictly on both sides of the term, with a collar wider
than all its tests. Perfect words have bounded marker
spacing. The output has only bounded changes between
these intact runs. All gate rows used on a legal
neighbourhood preserve legality and leave long flags
unchanged. In the inverse the two outer runs stay intact,
and their inner guard bits stay fixed, since the ordinary
walk preserves all longer stacks. All exterior terms of
$H_0$ vanish there on a perfect continuation. Failure
of $P$ on the changed word is tested entirely inside.
Thus the inverse is the finite inverse in this window
with outside annihilated, restricted to the positive
subspace. Its norm is bounded by the same coarse gap.
Even a completely dissolved interior marker does not
alter this argument. Extend the substitution using
the input pattern on the window and its fixed outer
guards, with zero elsewhere. Its output has an interior
coarse defect, so its adjoint kills perfect inputs and
$P X_R P=0$. It preserves every high and long flag
also on arbitrary continuations, because of the
unchanged guarded end runs. The same construction applies
term by term in the next layer. Proper site colourings
with sufficiently many colours make each stage finite
depth. Choose all terms homogeneous in B parity at each
degree, which holds initially and is preserved by the
inverse. All colours can be repeated periodically or
extended greedily across bounded seams.

Write $W$ for the three stages, so $W^\dagger A W$ is
the resulting bounded operator. In particular
$Q W^\dagger A W P_*=O_L(\epsilon^4)$, since the
first rotation deals with every gap in a perfect input.
All odd coefficients between words in $P$ vanish by
B parity. Moreover
$$
          (P-P_*) W P_* = O_L(\epsilon^3).
$$
Indeed the linear term is off $P$, the new degree-two
generators have zero $P,P$ block, and two first-gate
actions can restore $P$ only by undoing the same
shortening in the same gap. The constants with subscript
$L$ in this paragraph and the next are used solely to
identify Taylor coefficients on a fixed ring.
## Identifying the coefficients before estimating errors

In the flag-free short space put $E=-\kappa' L\epsilon^2$
and write $\mathcal F(E)$ for the Schur complement of
$A-E$ to $P$. The second coefficient annihilates $P_*$
and is diagonal in layouts. The fourth on perfect inputs
is scalar with no layout change by [the two-head
calculation](DOUBLE.md). Write it as $c_4 I$ there.
The previous rotations give
$(A-E) W P_*=O_L(\epsilon^4)$, using the second
compression and parity. Set $Z=P W P_*$,
$R=Q(A-E)W P_*$, $G=(Q(A-E)Q)^{-1}$. Then
$$
 P(A-E)W P_*=\mathcal F(E) Z + P A Q G R .
$$
The second term starts at degree five, and the first
through degree four equals $c_4\epsilon^4 P_*$. Returning
to the circuit basis cannot change this coefficient
because the entire residual starts at degree four.
Consequently from a perfect word the residual to a
different coarse zero layout starts at least at degree
five (in fact six by parity).

Now include $c_4\epsilon^4$ in $E$, redefining $R,G$.
Completion of the square gives
$$
       P_* W^\dagger(A-E)W P_*
             =Z^\dagger\mathcal F(E) Z+R^\dagger G R .
$$
The second term is of order at least eight. In the first,
the order-two coefficient on other layouts sees $O_L(\epsilon^3)$
on both sides. The order-four coefficient kills $P_*$
on both sides. The sixth on $P_*$ is exactly $T_J$ plus
a scalar by [the path expansion](PASSAGE.md#which-paths-enter)
and [(7)](QUANTUM.md). Spectral shifts only differentiate
lower scalar returns. This proves the compression identities
through degree seven without a choice of eigenbasis for
$T_J$.

The two scalar coefficients are proportional to $J$.
Indeed the rotated coefficients are local sums, and
subtracting the explicit $T_J$ leaves constants independent
of the bits, translation and legal gate colours by the
Schur identities. Repeat any large ring's perfect word
and colouring on a multiple ring. Every local diagonal
contribution repeats, so the constants per tape agree on
multiples, hence agree on any two sizes by a common
multiple. This also specifies how to compute $a_4,a_6$
on any sufficiently large finite ring.

## Full-space estimates

Here use only local bounds. The projected degree-two
payments and the degree-one far source were grouped
before taking absolute values. Subtract the remaining
bulk constants and the cut tape operator as in (12).
For a changed configuration entry sum the local terms
at its changed sites before estimating. This uses a
bounded enlargement since the depth, ranges and Taylor
degrees are fixed. If either endpoint agrees with a
perfect pattern throughout a sufficiently large window,
complete that endpoint to a perfect ring with a valid
colouring. Copy all the changes to the other endpoint.
All coefficient identities for that entry now apply
locally. In particular the coarse status of the modified
word can be read inside the window. A nonzero local
change cannot switch between distinct perfect origins.

For diagonal entries of degrees four and six the
subtracted residual sums to zero on every perfect
ring. On a perfect interval the residual sum is bounded
independently of its length. Close it into a perfect
ring by trimming and adding bounded collars and completing
the colours there. Only boundedly many terms change.
Short intervals obey the same bound directly. Thus
on defective words those diagonal errors cost
$O(\epsilon^4)$ times the number of nearby defects
summed over the ring. Odd diagonal terms vanish. The
second diagonal already has its explicit gap allocation.

For clarity, use prices $1,\epsilon^2,0$ according
as an endpoint in the enlarged neighbourhood has a
coarse defect, only a spacing failure, or is locally
perfect. Any nonextendible word has such a failure by
the clean-interval property. After the previously
reserved first and second payments:
* A degree-two remainder needs a coarse defect at one
  end. With a spacing failure at the other end it costs
  an $O(\epsilon)$ fraction of the two prices by the
  geometric mean inequality. Two coarse defects are
  cheaper to pay. Two spacing failures without coarse
  defects first need a payment at degree three.
* With one perfect end the residual to a coarse defect
  starts at degree four, and to a spacing failure at
  degree five or later by the coefficient identities.
  Spend a sufficiently small fixed fraction of the
  failed price and use $2|ab|\le\lambda |a|^2+
  |b|^2/\lambda$. The cost on the perfect end is at
  most $C\epsilon^8$ in either case.
* Remaining off-diagonal entries between perfect ends
  vanish through degree seven. Taylor tails cost
  $C\epsilon^8$ per site by finite depth. The upper
  errors fit the same bound after a small fraction
  of high prices is used.

All incidence counts are bounded for this fixed member.
Positive shares of the prices remain, yielding (12).
The large upper terms were never expanded in $\epsilon$.
Codex GPT-6, 2026-12-19. No independent review.
For finite checks run `python3 ../d4_long_marker_20261219/tied.py`
and `OPENBLAS_NUM_THREADS=1 python3 quantum.py` with NumPy
and SciPy in a few seconds. These check the upper price
ingredients and the two-head formula respectively. The
volume-uniform estimate uses the proof above.
