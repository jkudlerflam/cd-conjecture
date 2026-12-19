# Exponentially small sensitivity of a whole low spectrum to a parity seam

## Result

**[Proved.]** Consider a ring of $J$ finite-dimensional cells
with onsite parities $p_j=\pm1$ and a Hermitian Hamiltonian
with terms of bounded range preserving parity on their supports.
Write $H_+$ for this Hamiltonian and $H_-$ for insertion of
the parity twist at the closing seam: conjugate each crossing
term by the product of onsite parities on the initial piece
of its support. Labelled intervals are shorter than half the
ring. Different cuts are related by onsite parity products.

The hypotheses below hold for the [physical applications](MODELS.md)
at sufficiently small fixed coupling. Their consequences are:

1. For either seam the odd sector has energy at least $c>0$
   above the unrestricted minimum.
2. With $E_*$ the lower of the two unrestricted minima, let
   $N_\pm(u)$ count levels including multiplicities through
   $E_*+u$. Uniformly for $0\le u\le c'$,
   $$
       N_\pm(u)\le N_\mp(u+C e^{-aJ}).                           \tag{1}
   $$
   Here $a,c',C>0$. One can count inside fixed common diagonal
   conserved charges as well, with the same energy origin.
   The statement allows gapless internal excitations.
3. In particular, if parity is reduction modulo two of
   an integer onsite charge, spectra at any flux $\phi$ and
   at $\phi+\pi$ satisfy (1) whenever the hypotheses hold
   uniformly at flux $\phi$. This says nothing about the
   response to a smaller flux increment.

The assumptions and proof do not require translation symmetry.
They can be used after a local change of frame if the changes
give equivalent seam Hamiltonians in the new frame and preserve
the charges being counted.

## Local hypotheses

Use a product basis diagonalizing the onsite parities.
$H_\pm$ are considered as a family with a small parameter.
For either seam let $E(v)$ denote the quadratic form of that
Hamiltonian above its own minimum. Let $n_I$ count odd cells
in a set $I$. Require fixed $C,s$ and $\varepsilon\to0$ such
that for every $I$ and vector $v$
$$
      \langle v,n_I v\rangle\le C(E(v)+\varepsilon|I|\|v\|^2).
                                                                    \tag{2}
$$
Each matrix transition has a supporting interval of at most
$s$ cells. Require in addition the following absolute bound on
transitions which change the local parity pattern and touch $I$:
$$
       \sum_{x,y}|(H_\pm)_{xy}v_xv_y|
         1_{\{\text{such a transition}\}}
           \le C(E(v)+|I|\|v\|^2).                              \tag{3}
$$
Require (3) via a common diagonal majorant: the middle weight
between its two sides is a sum of endpoint probabilities with
nonnegative coefficients independent of $v$ and identical
for either seam. It must dominate the absolute sum and be
bounded above by the displayed right side in both seams.
Enlarging $I$ by a fixed number of cells is harmless by
$|I^{+d}|\le(2d+1)|I|$. If more than one term contributes
to a transition one can use the sum of absolute values.
We use $J>4s$. The local lift of a parity-changing move
used below is unique: the changed bond signs are fixed by
the changed parities up to global sign, and only one of
the choices has support at most $s$.

## Odd-sector cost

For a configuration on the line put signs $u_j$ on the bonds
with $u_{j-1}u_j=p_j$. These signs are defined up to global
reversal and acquire the total parity after one period.
For an interval of $R$ bonds let $d_I$ be the fraction
disagreeing with the closer constant sign. A move can change
at most $s$ consecutive signs up to a common reversal since
it preserves parity on its support. On $d_I\ge\delta>0$ at
a fixed base scale $r$ there must be an odd cell between
the tested bonds, so (2) gives a positive cost chosen before
$r$ by subsequently decreasing $\varepsilon$. For a Lipschitz
partition at length $R$ changing by at most $B/R$ per changed
sign, (3) gives the localization error
$C_s(B/R)^2(E(v)+R\|v\|^2)$.

Consequently the [overlap proof for cumulative parity](../marker_order_20261218/PARITY.md)
applies with unit energy scale, using $r$ large and fixed.
In particular
$$
    c_0\Pr(d_I\ge3\delta)\le E(v)+
                     C_\delta(E(v)+1)/R
$$
for unit vectors and dyadic lengths $R=2^jr\le J$.
A bounded overlapping cover at scale $J/8<R\le J/4$ cannot
have all distances below $3\delta$ on an odd configuration:
successive majority signs would have to agree even across
a full winding. Summation proves item 1.

## Lifting the even sector

Each even word $x$ has two periodic sign lifts $(x,u)$.
Lift each matrix element from $x$ to $y$ by updating the
signs on bonds inside its support with both external signs
unchanged. For a full specification use the ratio rule,
progressing from left to right. The right external sign is
unchanged by evenness. Reverse moves undo the update, giving
a Hermitian operator $\bar H$ commuting with global reversal
$C:u\mapsto-u$. Use the amplitudes of $H_+$.

Use the closing bond sign as the two-valued coordinate over
each word. In the symmetric subspace the lifted operator is
$H_+$ on even words. In the antisymmetric subspace a lifted
transition gains a factor $-1$ precisely when the closing
bond sign changes. This occurs exactly when the support
crosses the cut with odd parity change on its initial piece,
so the second block is $H_-$ on even words. By item 1 the
joint minimum is $E_*$. This representation uses a constrained
basis with no increase to the physical on-site dimension.

The diagonal odd counts have the same expectation in the
lift as the sum over its two blocks. Thus (2) still holds
relative to $E_*$. The local absolute bound (3) holds too:
for fixed $x,y$ the lifted element matches the two sheets
by a permutation, with modulus the same in either seam.
Writing the two sheet amplitudes as sum and difference of
the block amplitudes would introduce cross terms in an
absolute sum. Use the common diagonal majorant in (3).
Summing that majorant over the sheets is the
same as summing over the two blocks. Since each sign-changing
move has a changed parity within distance $s$, (3) with a
fixed enlargement bounds all sign-changing moves in the lift.

## Exponential comparison

Use the [exponential localization proof](../marker_exponential_20261219/README.md)
for two constant templates on the lifted bond signs, measured
as binary variables. The following details give its extension
to this setting.

* In a collection of $k$ disjoint bad intervals of lengths
  $[r,4r)$ there must be at least $k$ odd cells within their
  union of interiors. Equation (2) with $\varepsilon r$ small
  gives the simultaneous cost $c_2 k$ with $c_2$ chosen before
  $r$. The local matrix assumption is the lifted bound above.
* In [the block proof](../marker_exponential_20261219/BLOCKS.md)
  take a single scalar mean of the indicators per interval,
  so the period parameter in the estimates is one and the
  possible phases are $0,1$. Their separation is one on
  every overlap. The identity for the raw distance is
  $d_I=\min(u_I,1-u_I)$ for mean $u_I$. Leaf lengths need
  no divisibility restriction. The same rounded map, ambiguous
  child test and joint partitions work: two different rounded
  children have weighted mean in $[1/3,2/3]$. The proof uses
  only diagonal multipliers on the allowed configurations and
  the matrix bound, both valid on the constrained lift.
* The [activity estimate](../marker_exponential_20261219/ACTIVITY.md)
  and [nested ramps](../marker_exponential_20261219/MOMENTA.md)
  now give exponentially small norm and energy tails relative
  to $E_*$ throughout a fixed low spectral window, at fractional
  distance at least $6\eta$ from the two constants, with
  $\eta=1/1000$. Instead of translating a template, reversal
  exchanges them. Multiply by $+1$ on the $7\eta$ ball about
  the positive sign and $-1$ on the opposite ball, zero
  elsewhere. This diagonal map anticommutes with $C$ and
  commutes with all diagonal charges on the base words.
  Its norm loss and energy increase are bounded exponentially
  on each counted subspace by the double commutator of
  [the momentum proof](../marker_exponential_20261219/MOMENTA.md#shifting-the-momentum).
  Indeed one move changes at most $s$ signs, so every move
  touching either boundary lies in the previous tail.

Applying the variational principle from each reversal block
to the other gives (1), taking $c'$ below the odd cost.
In the presence of a conserved integer charge a seam phase
increase by $\pi$ is exactly insertion of parity. This gives
item 3.

Proof by Codex (GPT-6), 2026-12-19. Analytic proof without
independent review. The exponential comparison concerns the
spectrum, without asserting an exact unitary symmetry.

Run `python3 check.py` here (standard library, under one
second) for the [exact finite sign check](check.py).
For every even parity word on 7 through 10 cells, every
parity-preserving change on one to three consecutive cells
and each sign lift, the endpoint sign changes precisely
by the seam factor. All 124,544 comparisons passed.
