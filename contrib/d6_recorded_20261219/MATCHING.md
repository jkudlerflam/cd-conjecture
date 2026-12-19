# Full-space comparison for the three nearest-neighbour schedules

**[Proved]** Fix the even $n$ and path controls of the
[band theorem](BAND.md), and use any schedule in
[the local calculation](LOCAL.md). Take $t,g>0$ sufficiently
small, $b=n+4$, $\omega=u^2t^{2k}$, $\Delta=\omega g^4$ and
$L=bJ$ sufficiently large, with cutoffs uniform in this region.
On two perfect payloads write $R_g$ for their exact negative
two-record return and $c_g$ for its normalized trace.
Thus $c_0=-2F_n$ and $c_g-c_0=O(g^2)$. Define $X_g$ on $J$
payloads by using $(R_g-c_g I)/g^4$ at each junction and
$E_\beta$ on internal bonds, with the regular limit at $g=0$.
Its real intercell matrix in the notation of
[the thermal calculation](../small_marker_order_20261219/THERMAL.md#thermal-integral-including-coincident-crossings)
is $-8B$ of [BAND.md](BAND.md). Put $a_g=\omega(\nu+c_g)$.

## Operator comparisons

Record the positions and actual values of all nondata letters.
In each resulting block the remaining bits are independent.
A good cell is $APPB$ followed by $n$ bits with the next
$APPB$ starting immediately afterwards. Let $m$ count all
sites outside good cells and $X_g^{\rm cut}$ the internal
terms on good cells and junctions between adjacent good
cells. On the **entire** rotated space of [ORDER.md](ORDER.md),
$$
     \widetilde H\ \ge\
            J a_g+\Delta X_g^{\rm cut}+c\omega m-C\omega t L .   \tag{1}
$$
On the sum of all $b$ perfect blocks the compression differs
from the corresponding copies of $J a_g+\Delta X_g$ by at most
$C\omega tL$ in norm. The rotations can change any marginal
of a translation-invariant state on $s$ sites by at most
$Cst$ in trace norm, including after translation averaging.

To prove these bounds, retain the mixing terms in the
[fixed-range payments](ORDER.md#positive-payments). The high,
medium and spacing margins together pay $c\omega m$. Indeed
every site with a clean fixed-width neighbourhood is covered,
and each positive test can appear in only boundedly many such
neighbourhoods. On matched gaps the local calculation gives
the exact $R_g-R_0$ after removing the zero-mixing scalar.
The exchange changes only data bits, so it preserves every
record. Retain these operators on good cells throughout the
whole space. Discrepancies touching a failed high or medium
test have local size $O(\omega)$ for these bounded extensions.
Two-sided payments absorb them or one-sided payments cost
$O(\omega^2)$ on a clean endpoint, within $O(\omega t)$.

On clean entries the missing junctions and internal bonds
number at most $Cm$ per input. At each omitted junction the
correction is $O(g^2)$ by the record cancellation and fixed
radius, and each internal edge costs at most $g^4$ in
spacing units. As the matrix is Hermitian, equal payments
cost at most $C\omega g^2m$ as a diagonal form. Replacing the
number of retained junctions by $J$ for the correction $c_g-c_0$
costs the same order. Absorb both in the remaining margin.
The zero-mixing scalar is $-\omega\kappa L=Ja_0$. This proves
(1) and the perfect compression, since distinct full origins
cannot be joined by a term of fixed range on long rings.
The marginal bound follows by telescoping the actual circuit
gates in the union of their cones, then using convexity.

## Thermal and spectral consequences

Write $f(T)$ for the unrestricted free energy per $b$ sites
after the thermodynamic limit, and $f_g^X(x)$ for the spin
free energy per payload. For $0\le T\le c\omega$,
$$
       f(T)=a_g+\Delta f_g^X(T/\Delta)
                     +O(\omega t+T e^{-c'\omega/T}).             \tag{2}
$$
Indeed the block count for $m>0$ including unretained
multiplicities is at most $\binom Lm C^m$. After specifying
uncovered sites, each covered run starts with a marker and
tiles uniquely. Join good runs and add $m/b$ payloads in
a gap, changing at most $Cm$ terms of bounded norm in $X_g$.
The spin trace comparison costs $C\Delta m$ in energy,
absorbed by (1). The Gibbs variational lower trace bound
uses a perfect block. The upper bound from eigenvalue
monotonicity and the binomial sum costs the error in (2),
with at most $\log b$ extra in finite log trace. This is
the [unrestricted trace argument](../small_marker_order_20261219/THERMAL.md#trace-comparison)
with an on-site record and fixed local range.

For fixed small $g>0$, or more generally allowing $g$ to
vary, take $J\to\infty,t\to0$ with $J^2 t/g^4\to0$.
Put $E=f(0)$ and $e_g=f_g^X(0)$. The ordered levels of
$(J/\Delta)(H-JE)$ match $b$ copies of $J(X_g-J e_g)$ to
$o(1)$ at every index where either list is below any fixed
upper cutoff. For each fixed $\lambda>0$ the centred traces
also obey
$$
  b^{-1}\operatorname{Tr}\exp[-\lambda(J/\Delta)(H-JE)]
    -\operatorname{Tr}\exp[-\lambda J(X_g-J e_g)]\to0.            \tag{3}
$$
Here the reference follows the actual mixing. No replacement
of $X_g$ by its limiting symbol is needed. For uniform free
estimates, the sum of the negative bands has bounded second
derivative as a **measure** uniformly in $g$. Indeed it is
the infimum over $0\le R\le I$ of $\operatorname{tr}(Rh_g(k))$,
whose second derivatives are bounded above uniformly by the
bounded matrix coefficients. Subtract a common quadratic on
a lifted interval to get concavity. On the circle the resulting
upper measure bound and zero total second derivative also bound
total variation. The Fourier coefficients are therefore uniformly
$O(j^{-2})$. Both momentum grids have $O(1/J)$ sea errors.

The congruence to the diagonal sine pencil in [BAND.md](BAND.md)
and the uniform positive lower bound on the signed symmetric
part compare ordered singular values to the absolute scalar
sines up to fixed factors. Consequently there are at most
$C(1+Jh)$ levels within $h$ of zero, a mode within $C/J$
and uniformly bounded centred spin traces at inverse temperature
$\lambda J$, using the [parity grids](../small_marker_order_20261219/PACKET.md#exact-spin-projection).
These facts cost no minimum distance between crossings.
The error in (1) on the scaled ring is $O(J^2t/g^4)$ and
every imperfect block costs at least $c Jm/g^4$ beyond the
corresponding filled minimum before this error. Min–max gives
the ordered assertion. In the upper trace comparison the
additional factor from these blocks is bounded by
$(1+C e^{-c\lambda J/g^4})^L-1=o(1)$. The compression on all
origins gives the matching lower bound, proving (3).

## Interval entropy

For a translation-invariant physical density matrix of excess
at most $\varepsilon J\Delta$ above the actual compatible
ring minimum, take $t\downarrow0,\ell,J\to\infty$. At fixed
small $g>0$ put $\zeta=\varepsilon+t/g^4$. For $g\to0$ one
can first take $\zeta=\varepsilon+t/g^4+g^2$. Then
$$
  \ell(\sqrt\zeta+1/J)\to0\quad\Longrightarrow\quad
                  S(b\ell)=(n/6+o(1))\log\ell .                 \tag{4}
$$
For Gibbs states one may replace $\sqrt\varepsilon$ by
$T/\Delta$. Compatible thermodynamic limits may be taken first.

Here are the hypotheses for applying the [interval entropy
proof](../small_marker_order_20261219/ENTROPY.md). Translate-average
the rotated state and measure the on-site records. By (1),
joining, filling with even product states and averaging over cell
translations and parity gives a spin state of excess at most
$CJ\zeta$ for $X_g$ at fixed $g$, or $X_0$ at moving $g$.
The latter uses $\|X_g-X_0\|\le C J g^2$. Also
$\mathbb E m/J\le Cg^4\zeta$. The record is a local function
leaving every good payload intact. As in the cited proof, the
probability of meeting an uncovered site in an enlarged
$b\ell$ sample is $O(\ell g^4\zeta)$, and the same bound
controls the fraction of changed starts after joining.
Record entropy costs at most $\log b+O(1)+O(\ell^2g^4\zeta)$
on the sample, with bounded extra cost for parity and endpoint
trimming. The physical rotation error costs $O(\ell^2t)+o(1)$
in entropy, vanishing under the displayed condition. The
reference symbol has the same beta path, definite kernel
derivatives and $2n$ crossing multiplicity as required in
[the covariance calculation](../small_marker_order_20261219/ENTROPY.md#coincident-crossings-and-entropy).
That argument gives (4). The Gibbs excess follows by using
the finite trace bounds from (2) at twice the temperature with
the same mode count, giving $C(t/g^4+(T/\Delta)^2+J^{-2})$
in band units per cell before any reference replacement.

The results match a free theory of chiral Virasoro $n/2$ in
joint limits. They do not establish the interacting charge at
fixed nonzero couplings.

Codex (GPT-6), 2026-12-19. Analytic proof. No independent review.
