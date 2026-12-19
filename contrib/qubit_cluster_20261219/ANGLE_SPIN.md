# The four-hole cloud created by real microscopic hopping

**[Proved, with numerical intervals from ball arithmetic.]**
Use the [physical qubit bond with detuning](ANGLE_GAP.md),
$u>U(\theta)$, $\phi=\pi/2+\theta$, $z=(4u-14/3-\mu)/2$.
Put $K=4\theta$ modulo $2\pi$ and
$\beta=-2u\cos\phi$. On four holes let $G_{4,\theta}(K)$
be the total momentum $K$ fibre of the [angular
operator](HOLE_ANGLE.md), and $e$ the unit vector on
gap triple $(1,1,1)$. Define
$$
 \begin{aligned}
 F_z&=(G_{4,\theta}(K)-4z)^{-1},\qquad
 g_4(z)=\langle e,F_z e\rangle,\\
 A(z)&=u^2/2+\beta^2 g_4(z)/2 .
 \end{aligned}                                                    \tag{60}
$$
Use these in either of the following regimes.

1. For fixed $z<0$ at **any** such angle the unrestricted
   physical spin ground energy per site $e_s$ and
   particle density obey
   $$
     e_s=-(\mu+6)\epsilon^2/4-A(z)\epsilon^4/2+O(\epsilon^6),
     \qquad
     \tfrac12-\rho_{\rm spin}
            =\epsilon^2\beta^2\|F_z e\|^2+O(|\epsilon|^3).        \tag{61}
   $$
   Thus when $\beta\ne0$, density differs strictly from
   half filling for all sufficiently small nonzero pairing,
   even with a [gap above the doublet](ANGLE_GAP.md).
2. For $K\ne0$ the inverse exists also in a neighbourhood
   of $z=0$. Let $f_s$ denote physical free energy per
   site there at physical temperature $\epsilon^2\tau/2$.
   Define the relative pressure
   $$
       P_s=-2f_s/\epsilon^2-2-(2+\mu)/2-\epsilon^2 A(z).
   $$
   As $\lambda\downarrow0$, $0<|\epsilon|=o(\lambda)$,
   $z=\lambda^2 b$, $\tau=\lambda^2 t$, fixed $t\ge0$,
   $b\in\mathbb R$, we have
   $$
             P_s/\lambda^3\ \longrightarrow\
                            \tfrac12\mathcal P_u(b,t).            \tag{62}
   $$
   The same scaled density and entropy limits as
   [(41)](HOLE_SPIN.md) follow. The symmetric line
   has $\beta=0$ and its finer [shifted result](SHIFT.md)
   uses a different inverse.

At $u=1$, $\phi=1.53$, the physical packed coefficient
at the edge satisfies
$0.50086827054<A(0)<0.50086827055$.
At $z=-1$ the coefficient of the density loss satisfies
$0.0001050289571<\beta^2\|F_{-1}e\|^2<0.0001050289572$.
This does not extrapolate the packed regime to the
candidate two-mode density.

## Why the fibre is gapped

Use the token convention of [the one-to-five
substitution](SHIFT.md#one-local-substitution), and
multiply particle words by $(-i e^{i\theta})^{\sum x_j}$
as basis vectors. The nearest hop is negative after
compression. The [physical cubic source](../cusp_validation_20261109/PROOF.md)
has after scaling an additional distance-two removal
amplitude $\beta$ **before** gauging. It removes two
particles $1010$, giving four zeros. On an alternating
input let $l$ be the first token of this pair and choose
the origin so particles are at odd positions.
The first physical position is $2l-1$. Gauging multiplies
the removal by $(-i e^{i\theta})^{4l}=e^{iKl}$. Thus
the source creates four consecutive holes at momentum
$K$. The other alternating phase merely adds a constant
phase. The distance-three process still annihilates
both perfectly packed inputs.

The fibre convention is a wave $e^{iK y_1}f(d_1,d_2,d_3)$,
where $y_1$ is the first hole and $d_i$ the positive gaps.
The diagonal is $8u$ minus $2/3$ per nearest contact
and per consecutive contact pair. From an input with
$y_1=0$ move one hole or one adjacent pair by $s=\pm1$,
retaining order. The column entries are respectively
$-u$ or $e^{2i\theta s}$ times $e^{-iK y'_1}$ with the
new first position $y'_1$. By the [positive
comparison](HOLE_ANGLE.md#an-all-count-upper-bound),
$$
    G_{4,\theta}(K)\ge (u-U(\theta))D_4(K)
                  \ge (u-U(\theta)) |K|^2/\pi^2 ,
$$
using the representative $|K|\le\pi$. Indeed in the
free antisymmetric momentum basis the four kinetic
energies sum to at least $4\sum k_j^2/\pi^2$, with
the total momentum fixed modulo $2\pi$. This bound
applies to each fibre by continuity on finite tests.
It also holds with any certified upper bound for
$U$ in place of its exact value. Thus (60) is uniformly
gapped on compact subsets specified above. The vector
$f=F_z e$ decays exponentially in its gaps. Expand the
inverse as a geometric series after dividing by a fixed
upper spectral bound. Each power propagates only a
bounded number of gap steps per factor and the norm
tail decays geometrically.
## Dressing the alternating inputs

Use the open physical reduction through degree five
and its [positive-temperature comparison](HOLE_SPIN.md#reduction-at-positive-temperature).
It applies unchanged with the complex hop, using the
additional distance-two term in $B$. In particular
the subtracted fourth-order diagonal is still
$-u^2 L/2$ at either perfect word up to end terms:
the first rotation kills that word and the second
off-block column has the same squared norm and penalty.
We do not assume the stronger symmetric cancellation.

For each starting particle token $l$ in an alternating
interval, let $R$ replace a run of $m$ particle tokens
by $m+2$ tokens with four holes beginning at $l$ and
with gaps $d$. Both words have physical length $2m$.
Take $m$ large enough to contain the indicated gaps
with spare end tokens, for instance $m=4+\sum d_i$,
and require a preceding zero to mark the start. The
coefficient is the gauged phase of the distance-two
removal there times $f(d)$. Explicitly use
$(-i e^{i\theta})^{2j+2} f(d)$ for physical start
$j$. Sum over shapes and starts, omitting terms not
fitting an open interval. This defines an exponentially
local sum in physical words with both row and column
absolute sums controlled on each interval. The output
ends in zero and has the same exterior parsing. Its
matrix elements in the bulk map either packed input
to the desired four-hole packet. Here $R$ denotes
only the hole-increasing direction.

Conjugate by $\exp(\epsilon S)$ with $S=\beta(R-R^\dagger)$.
As in (52) the first two coefficients after the leading
$G_\theta-zh$ are
$$
 \begin{aligned}
 B'&=B+[S,G_\theta-zh],\\
 C'&=C+[S,B]+\tfrac12[S,[S,G_\theta-zh]] .
 \end{aligned}
$$
The complete first coefficient kills each perfect
column on the infinite line, by
$(G_{4,\theta}(K)-4z)f=e$. The new second coefficient
has perfect diagonal per physical site $-A(z)$ after
averaging the two sites of one cell. Indeed per input
particle token the commutator with $B$ contributes
$-2\beta^2 g_4$ and the half double commutator
$+\beta^2 g_4$. There is one such token per two
physical sites. The terms with a distance-three
source have zero expectation here. These identities
use contraction with one input per possible starting
position, with the same Fourier convention on both
sides. The third scaled coefficient still changes
particle count by $2\bmod4$.

## Bounds uniform in system size

The finite commutator expansions used here have
exponential bounds also in absolute row and column
sums. Indeed each original summand of $R$ is a
single substitution with an exponentially small
coefficient and polynomially many choices at each
length. Intersecting intervals in a fixed number
of brackets costs only polynomial range factors,
and both matrix norms are submultiplicative.
Taylor's integral remainder uses a unitary conjugate
of a fixed nested commutator of norm $O(L)$, yielding
$O(\epsilon^4 L)$ at this scaled order. End omissions
cost $O(1)$ since the same weighted sums have finite
first moments.

With $k$ the mean hole count and $d$ the mean of
$G_\theta$ plus a bounded open end correction, the
following estimates hold:
$$
\begin{aligned}
 |\langle B'\rangle|&\le C\sqrt{(k+1)(d+1)},\\
 |\langle C'+L A(z)\rangle|&\le C(k+1+\sqrt{L(d+1)}).
\end{aligned}
$$
Here is a locality detail for the first estimate. Group
the forward entries by the first and last changed sites
and the alternating input phase. For each local term
subtract its action on that perfect input with only the
changed interval and one fixed unchanged collar on each
side retained as controls. Pad first so both collars
are present. Use the same collar for each occurrence of
a given interval. These subtractions sum to zero by the
perfect-column identity, up to summable end losses.
Indeed the output letters outside the changed interval
are the original alternating letters. The remaining
entries require a $00$ in the input window. The procedure
preserves the exponential bounds: there are polynomially
many choices of endpoints and the vector for a given
input has absolute sum bounded by the original column
norm. Restrict these local rules to legal words.

At the output there are at least four additional $00$
bonds in the enlarged window by the change of particle
count. On windows of length $r$, the summed two-hole
tests are bounded by a polynomial in $r$ times $d+1$,
by telescoping to coincidence as in the
[nearby-hole estimate](HOLE_SPIN.md#smallness-of-the-number-changing-column)
and $G_\theta\ge cD$. Single-hole tests cost $O(r)(k+1)$.
Cauchy-Schwarz with the absolute row and column bounds
then proves the first inequality. For $C'$ the
count-preserving changes need a defect at both ends,
and diagonal perfect values cancel on pairs of sites
after subtracting the average. All other changes require
the two-hole test on at least one end. The same reasoning
gives $C\sqrt{L(d+1)}$ for the cubic scaled coefficient.

Thus the [pressure comparison](HOLE_SPIN.md#transferring-the-pressure)
with the new subtraction has errors bounded by
$\eta d+C\eta^{-1}(\epsilon^2 k+\epsilon^4 L)+O_\eta(1)$,
uniform for $z$ in the indicated compact neighbourhoods.
This proves (62) as there, including derivatives since
the new subtraction has bounded $z$ derivative times
$\epsilon^2$. At fixed negative $z$ both gas comparison
pressures vanish at zero temperature for small pairing
and fixed $\eta$. This gives the energy expansion
uniformly on a neighbourhood of $z$. Take secants of
length $|\epsilon|$ of the pressure **before** subtracting
$\epsilon^2 A(z)$. Its derivative is $1-2\rho_{\rm spin}$.
Since $g_4'=4\|F_z e\|^2$ and the second derivative
is bounded, this proves (61).
## Reproduction

Run `OPENBLAS_NUM_THREADS=1 python3 angle_four.py` with
NumPy, recent SciPy and python-flint here in a few seconds.
The [certificate](angle_four.py) uses 128-bit balls at
$\phi=153/100$, $u=1$, $z=0,-1$. It takes a floating
point trial $v$ on $1\le d_i\le15$, evaluates the
entire residual $r=e-F_z^{-1}v$ including exterior rows,
and uses a strict lower spectral bound $\Delta$ from
the fibre estimate with $s=1$ in (59a). Then
$$
 0\le g_4-\operatorname{Re}\langle v,e+r\rangle
       \le\|r\|^2/\Delta,\qquad
          |\|F_z e\|-\|v\||\le\|r\|/\Delta .
$$
[Certified intervals](angle_four.txt).
Run `OPENBLAS_NUM_THREADS=1 python3 angle_check.py`
with NumPy and SciPy for a separate [full physical
calculation](angle_check.py) at $z=-1$. Its [finite
values](angle_check.txt) illustrate the approach to
the bulk coefficient. They do not enter the bounds.
Codex GPT-6, 2026-12-19. No independent review.
