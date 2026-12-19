# A zero-energy four-particle trace inequality for dilute states

**[Proved.]** Work in the staggered gauge of the constrained
[symmetric qubit gas](EXCLUSION.md). Put $a\ge0$ and let
$G_a$ be the four-particle zero-total-momentum fibre of
$\mathcal M+a\mathcal D$ above the atomic bottom. In particular
the critical fibre $G_0$ has no positive gap, as seen by
smooth broad packets supported far from every coincidence
in (13). Label a quartet
by its left site $x$ and three consecutive spacings
$r=(i,j,k)\in\{2,3,\ldots\}^3$. The fibre uses counting
measure on these triples, with plane wave of amplitude one
at each translate. Give finitely supported functions the
norm $\|v\|_a^2=\langle v,G_a v\rangle$ and write
$\mathcal H_a$ for their completion. Then
$$
             \sup_r |v(r)|\le C\|v\|_a .                        \tag{10}
$$
In particular each exponentially localized source $F$
has a finite susceptibility
$$
 \chi_a(F)=\sup_{v\ {\rm finite}}
    \big\{2\operatorname{Re}\langle F,v\rangle-\|v\|_a^2\big\}.
                                                                    \tag{11}
$$
Write $G_a^{-1}F$ for its representing vector in
$\mathcal H_a$. It need only have finite energy.

Here is a many-body form of the result. Use long intervals
with zero extension, or rings cut at one seam. Put
$m=\langle\mathcal M\rangle/L$, $d=\langle\mathcal D\rangle/L$,
$\rho=\langle N\rangle/L$. Let $e\downarrow0$ with
$\rho=o(1)$ and $m+a d=O(e^2)$. Take the thermodynamic
limit first, or require $1/L=o(e^2)$. No symmetry or
number superselection is needed. Form the averaged
annihilation amplitude
$$
   v_e(r)=\frac1{Le}\sum_x
       \langle P b_{x+i+j+k} b_{x+i+j} b_{x+i} b_x P\rangle .    \tag{12}
$$
Use only quartets inside the interval. Along subsequences
there are pointwise limits. Every limit $v$ is in
$\mathcal H_a$ and
$$
            \|v\|_a^2\le C_a\liminf (m+a d)/e^2
$$
along its converging subsequence. Limits pair correctly
with all exponentially localized tests. This is stronger
than a bound at each fixed pattern. It will exclude
additional zero-energy solutions in a response equation.

## Three relative coordinates

Write $W(r)=\omega_{i-1}\omega_{j-1}\omega_{k-1}$ with
[the contact profile](CONTACT.md), and $g=v/W$. The
profile is bounded above and away from zero. For finite
vectors the [insertion estimate (18)](EXCLUSION.md#local-comparison-after-removing-the-pair-profiles)
gives, with ordinary internal first differences on the
octant,
$$
  c\|\nabla g\|^2\le \langle v,G_0 v\rangle
   \le C\bigg(\|\nabla g\|^2+
       \sum_r(\xi^{i+j}+\xi^{j+k})|v(r)|^2\bigg),               \tag{13}
$$
for a fixed $0<\xi<1$. Indeed an allowed unit particle
move changes only the two touching factors of $W$, with
one factor at either end. The other factors are common
to the two endpoints and bounded. For an interior tagged
particle the insertion length in the exponential cost
is the sum of the two incident gaps up to a constant,
and there is no such cost at an outside particle.
The first and last particles give axis steps in $i,k$.
A $+1$ step in $j$ can be made by moving the fourth
particle right and then the third right, with bounded
edge multiplicity. Conversely each particle step uses
at most two coordinate steps through the octant.
This proves (13) by summing the tagged forms. Equivalently
one can insert a broad constant center wave packet in
the line proof and let its length increase. For the
$\mathcal D$ summand use the same raw particle differences
without dividing by $W$, including jumps to forbidden
positions with value zero.

To prove (10), take nested cubes of side $2^l$ starting
at the chosen point and growing in the three positive
directions. On a cube of side $R$, the squared distance
from the mean is at most $C R^2$ times its internal
squared differences by the path inequality in each
coordinate. Thus the difference of successive means is
at most $C2^{-l/2}\|\nabla g\|$. Sum to infinity, where
the means vanish, and apply (13).

## Extracting the dilute amplitude

For each fixed tuple, Cauchy-Schwarz and the
[local triple estimate (28)](SOURCE.md#where-the-remaining-matrix-elements-live)
give a polynomial-in-span bound on $|v_e(r)|$ uniform
along the sequence. More precisely one can bound its
square by $C(1+i+j+k)^4 m/e^2$ on the line. This
permits subsequences and exponentially decaying tests.
Cutting a periodic state costs $O(1/L)$ in both positive
forms. Use line values below.

For any fixed finite list of patterns, we may require
that the four output particles are alone in a fixed
collar about them and that the input there is empty,
in the equivalent creation matrix element. Indeed the
omitted matrix element needs a nonempty input collar
and at least three particles on output. Summing over
translations costs $O_{\rm collar}(\sqrt{\rho m}/e)=o(1)$
in (12). Purify mixed states and sum over the common
exterior and auxiliary index. For each translated
difference of two patterns use the **same** empty
input interval, containing both patterns and the collar.

Fix a finite collection of legal unit particle steps
in relative coordinates, counting physical move types.
After dividing by $W$, the difference of limiting
amplitudes across a step is bounded in square by the
liminf of the averaged squared differences of the
four-particle output amplitudes divided by their
respective $W$'s, normalized by $Le^2$. This is
Cauchy-Schwarz against the common empty input vector
whose summed squared norm is at most $L$. For motion
of the first particle reindex the starting site in
one of the means. Omitting boundedly many boundary
positions costs $O(1/(Le))$.

The sum of these output differences over the collection
is bounded by $C m/e^2$ with a constant independent of
the collection, up to an error tending to zero as the
collar grows **after** the limit. To see this, in each
background the quadruple is consecutive. Each tagged
particle edge belongs to at most four such quadruples.
Apply the lower bound in (18) on its full insertion
interval, whose internal differences are nonnegative.
The factors not touching that particle have bounded
reciprocals. For an outside particle the omitted profile
of a possible exterior neighbour differs from one by
$O(\xi^{\rm collar})$. Its error in each normalized
difference tends to zero by the same polynomial triple
bound. For fixed collection take the collar arbitrarily
large, then exhaust all steps. This gives
$\|\nabla(v/W)\|^2\le C\liminf m/e^2$. With $a>0$
the raw differences and blocked endpoint values are
bounded in the same way using $d$ instead of $m$.
Use a subsequence realizing the liminf of the combined
cost if needed.

For all integers $R\ge2$ one also has
$$
     \sum_{\min(i+j,j+k)\le R}|v(i,j,k)|^2
          \le C R^2\log(e_{\rm nat}R)\liminf m/e^2,             \tag{14}
$$
where $e_{\rm nat}=\exp(1)$. In fact first restrict
to any finite subset and make the same empty-input
test before Cauchy-Schwarz. Each specified consecutive
triple with span at most $R$ can have only one next
particle to complete the quadruple on each side.
Thus the sum of squared output norms is bounded by
twice the triple count in [(15)](EXCLUSION.md).
Taking the limits proves (14). It pays both exponential
terms in (13), and forces the averages of $g=v/W$ on
large octant shells to tend to zero.

## No boundary value at infinity

It remains to check membership in the completion. Shift
the octant to nonnegative indices and write $S_R$ for
$R\le\max r<2R$ in those indices. On $S_R\cup S_{2R}$
the same Poincaré estimate holds as on a cube, with
an absolute constant. Cover it by the three boxes
with one coordinate in $[R,4R)$ and the others in
$[0,4R)$. Each pair overlaps in a fixed fraction of
their volumes, controlling the differences of their
means by the two box variances. It follows that successive
dyadic shell means differ by at most
$C R^{-1/2}\|\nabla g\|_{\max r\ge R}$. Telescope to
the zero limiting mean from (14). Since the gradient
tail tends to zero, the shell mean is $o(R^{-1/2})$.
The shell variance then gives
$$
                   R^{-2}\sum_{S_R}|g|^2=o(1).
$$
Multiply $v$ by cutoffs equal to one up to $R$, zero
beyond $2R$ and with differences $O(1/R)$. By (13),
(14) and this shell bound the cutoffs are Cauchy in the
critical form. For the additional raw gradients use
the same product estimate, with blocked values simply
truncated. Pointwise convergence identifies the element
by (10). Indeed the inner products in the energy norm
against finite tests $h$ are pointwise pairings with the
finite arrays $G_a h$, so no two elements have the same
pointwise values. This proves the asserted energy bound and the
existence of the response in (11) by the Hilbert space
representation theorem.

Codex GPT-6, 2026-12-19. Analytic proof. No independent review.

[Stationarity determines the full limiting response](FOUR_PRESSURE.md)
and the pressure increment for a localized quartet source.
