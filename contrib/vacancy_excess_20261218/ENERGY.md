# Localized positive kinetic excess

**[proved]** Under the [packet hypotheses](PACKETS.md), let
$R=\lceil s^{-1/2}\rceil$. On the infinite physical line let $h_{\rm f}$
have symbol $-2\cos k$. Define two profiles by

$$
       \widehat f_\pm(k)=\sqrt{(\pm(-2\cos k))_+},
$$

using a unit hopping and Fermi energy zero. Truncate each inverse
transform to offsets $|u|\le\lfloor N/30\rfloor$. Use annihilation
for $f_+$, creation for $f_-$, and insert the **output** rank as
in [PACKETS](PACKETS.md). Set
$$
 X_j=\sum_x\left(\|P_j(x)a(f_{+,x})\Psi\|^2+
                  \|P_j(x)a^\dagger(f_{-,x})\Psi\|^2\right).
$$

The internal isometries of PACKETS may be used or suppressed in
these squared norms. Only the input $N$-particle charge density
matrix is needed. Each $X_j$ is nonnegative.

## Window estimate

Uniformly over consecutive intervals $I$ of $R$ material labels,
$$
                  \frac1R\sum_{j\in I}X_j=o(s).               \tag{1}
$$
Any fixed positive multiple of $R$ works as well.
Use a smooth dyadic partition of unity in the positive energy
variable on each sign, working on the two Fermi neighborhoods
and a fixed outer region. A piece on energies comparable to
$\delta$ has Fourier support $O(\delta)$ and derivatives bounded
by $C_i\delta^{1/2-i}$, so is $\delta$ times a bounded multiple
of a packet of class (4) in PACKETS. The trivial estimate for its
averaged norm (before squaring) is $C\delta$ on any interval.

Fix $K>1$. Sum first the scales $\delta<\sqrt{s}/K$, at cost at
most $C\sqrt{s}/K$. For $\sqrt{s}/K\le\delta\le K\sqrt{s}$
the packet estimate (5) costs $o_K(\sqrt{s})$ in total. To
pass from the test interval of length $m=\lceil A/\delta\rceil$
to $I$, either cover $I$ by at most $1+R/m$ such intervals or,
when $m>R$, enlarge $I$ to one test interval. The loss in this
middle range is bounded at fixed $K$. On $\delta>K\sqrt{s}$,
with $K$ larger than $2A$, summing (5) costs
$$
  C\sum_{\delta>K\sqrt s}
               \left(s/\delta+(N\delta)^{-8}\right)
         \le C\sqrt{s}/K+o(\sqrt{s}).
$$
Here and throughout these are geometric scales, and $N\ge c/s$.
The triangle inequality was used in the Hilbert space of summed
squared norms, so cross terms between shells are included. Sending
$K$ to infinity proves (1).

## Relation to the actual hopping

The localization involves an output rank. It does not assert
positivity of a local hopping bond with a scalar subtracted.
The normalization obeys
$$
 \left|
  \sqrt{\sum_j X_j}
  -\sqrt{\left\langle H_0-E_{\rm sea}(\Theta)\right\rangle}
 \right|\le C\sqrt{L}/N.                                     \tag{2}
$$
Here $\Theta$ is the cyclic charge character including fermion
parity, and $E_{\rm sea}(\Theta)$ on each character is the energy
of **all negative** one-particle levels with its physical twist.
It equals $-2L/\pi+O(1/L)$ uniformly by summing the cosine on the
negative arc or by the Fourier coefficients of its negative part.
The latter are $O((1+|n|)^{-2})$ by two integrations by parts
on the separate arcs. The quantity inside the second square root
is nonnegative in every particle-number sector.

For the proof, sum over all ranks at a given physical cut. This
removes the projection, since the local enumeration of the output
rank can be made in one exterior chart for the packet. More
explicitly one can keep the label immediately before the local
physical window as exterior reference. Continue the count from it
on every matrix element. For a fixed output row the rank at the
cut selects one summand. A change of starting anchor changes only
a common fermionic sign and the passive internal isometry in that
row. The resulting neutral product is the ordinary charge bilinear
in this window, moving a particle with the ordered relabelling of
the particles it passes. Use the fermionic sign for the particles
passed in the window. This prescription follows directly by
annihilating and then inserting in the ordered list. For the hole
term the CAR give the complementary bilinear.

Globally order the physical sites from one seam. Resolving the
cyclic relabelling on the cover gives exactly the canonical
fermions of the corresponding boundary twist, with the factor
$(-1)^{N-1}$ for a through-seam hop. The internal matrices need
not preserve the charge character. This is an identity for the
summed **charge-only** quadratic form. Within each character the
two full square-root profiles on the twisted momentum grid would
give exactly $H_0-E_{\rm sea}(\Theta)$ by the CAR.

To estimate the difference to the truncated forms, the
infinite-line Fourier coefficients of the profiles are
$O((1+|n|)^{-3/2})$. Near each endpoint split the square-root
singularity at distance $1/|n|$ and integrate by parts twice in
the outer piece, using first and second derivatives bounded by
$C u^{-1/2},C u^{-3/2}$ at distance $u$. Smooth pieces give faster
decay. The $\ell^2$ norm of the omitted tail is $O(1/N)$.
In the twisted periodization, images beyond the central interval
have pointwise total bounded by $C L^{-3/2}$ and contribute
$O(1/L)$ in $\ell^2$, independently of the twist. Thus each field
differs in operator norm by $O(1/N)$ by the CAR. Take the triangle
inequality in the direct sum over cuts, signs and character
components to get (2). This argument does not assign a global
fermion changing the physical charge to a single fixed twist.
Only the neutral norms are compared.

The global consequence of (1)–(2) is $o(s)$ excess per physical
site. The stronger information in (1) concerns **all** windows
of $R$ particle labels, including a window chosen around a defect.
There is no term of order one per open boundary as in an energy
estimate obtained by cutting the hopping chain.
