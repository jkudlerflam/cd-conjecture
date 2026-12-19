# Crystal order for mobile seven-state trimers

## Statement

**[Proved.]** Use the [physical chain and notation](README.md).
Fix $n\ge1$, $b=n+3$. Choose strict selector constants as in
the [original scalar test](../d7_wall_compression_20261207/wall_device/SELECTOR_AUDIT.md)
or the [sharpened one](../d7_fixed_coupling_20261207/CHIRAL.md#scalar-selection-at-the-finite-certificate-controls)
with $\nu>0$. The weak controls $e,\chi$ may be arbitrary
fixed real numbers, including the [equal-strength choice](../d7_equal_trimer_20261219/README.md).
Write $M$ for the total material count, with indicator one on
$W,A,B,X_A,X_B$ and zero on $0,1$. For fixed controls there
exist $t_0,L_0,c,C,a_*,g_*>0$ such that $0<t<t_0$ and
$L\ge L_0$ suffice for the following conclusions. In particular
$t$ may be held fixed while $L$ grows.

1. For unrestricted periodic minima $E_L$ and bulk energy per
   site $\epsilon$, $|E_L-\epsilon L|\le C\tau t$ on compatible
   rings $b\mid L$. Otherwise $E_L-\epsilon L\ge c\tau$.
2. On compatible rings every ground state has exactly
   $M_0=3L/b$. Sector minima for $m\ne M_0$ obey
   $E_L(m)-E_L\ge\tau(c+g_*|m-M_0|)$.
3. In every translation-invariant thermodynamic limit of
   compatible ground states the physical material Bragg mass
   at $2\pi/b$ is at least
   $$
        \left(\frac{|\sin(3\pi/b)|}{b\sin(\pi/b)}-3\delta\right)^2
   $$
   for a sufficiently small fixed $\delta>0$. One can first
   prescribe arbitrarily small $\delta$, then choose the cutoffs.
4. On compatible rings let $N_P(u)$ count levels in physical
   momentum $P$ through $E_L+u$. For $0\le u\le c\tau$,
   $$
           N_P(u)\le N_{P+2\pi j/b}(u+C\tau e^{-a_* L})
                        \qquad(j\in\mathbb Z).
   $$
   This holds also inside fixed material and additive charges
   with the same energy origin.

These conclusions concern the unrestricted physical ground
space and the low spectrum. They strengthen the earlier
[positive triple density and momentum bound](../d7_trimer_translation_20261207/FILLING.md).
The physically separate question of the interacting central
charge remains open.

## Uniform reduction to a spacing comparison

All interaction norms in this proof use the exponential
weights and ring convention of [the rotation](README.md).
In the neutral space let $N_1$ count singleton marker runs.
Then
$$
 H_{\rm neu}/\tau=(4t^{-6})N_1+\mathcal A+t\mathcal B_t,\qquad
 \mathcal A=\nu N_W-Y_{\rm eff}^\dagger R Y_{\rm eff}.           \tag{1}
$$
Here $Y_{\rm eff}$ replaces the last three markers of each
maximal run of at least three followed by data by
$X_A W B-X_B W A$. The inverse $R$ is the two-carrier inverse
compressed **before inversion** to zero high bonds at $g=0$,
with the bridge omitted. The two interactions $\mathcal A$
and $\mathcal B_t$ have uniformly bounded local norms with
common labels.

Indeed the [fixed-ring Schur calculation](../d7_wall_compression_20261207/TRIMER.md#two-schur-reductions)
applies to (1) of the rotation proof itself. On the high
subspace the inverse **of that block** is
$t^{12}K^{-1}+O_L(t^{21})$. Its diagonal return adds
$-\lambda^2/U$ for every marker except a singleton, cancelling
the corresponding chemical potential even in the all-marker
case. The low source via one bridge has magnitude
$\lambda h/(2U)$ and the displayed two orientations. All
other one-step escapes have amplitude $O_L(t^{17})$ after
the high inverse and emission. The low inverse changes by
$O_L(t)$ from conversion and $O_L(t^6)$ from the Schur term.
The direct weak data terms have order $\tau t^2$.
These power calculations identify coefficients on **each**
ring. Uniform locality follows by the analytic series in
the rotation proof, including the $O(1+r)$ choices of a
returning bond at label $r$. The leading return also has
exponential labels by the bounded, positive, gapped low
two-head matrix and a geometric inverse expansion. Subtract
the Taylor polynomial through degree 28 on each label of
$H_{\rm neu}-t^{22}N_1-\tau\mathcal A$.
Those polynomials sum to zero on every ring. Cauchy's
estimate on a common smaller disk gives the asserted bound
after division by $t\tau$. Thus no term proportional to
the unmodified exterior length is needed when cutting (1).

For words with data and at least five markers, $\mathcal A$
is diagonal in the marker mask and scalar in every data
space. The [run calculation](../d7_wall_compression_20261207/wall_device/SELECTOR_AUDIT.md#the-cost-of-a-run)
applies also with singletons present, since the return still
has at least three markers remaining and its two occupied
intervals specify their shared separator. A singleton has
no source. Define a cell by its run $k$ and **preceding**
data gap $d$. Mark the cell if $(k,d)\ne(3,n)$ and let
$D_{\rm err}$ be the total number of sites in marked cells.
For the all-marker ring or fewer than five markers use
$D_{\rm err}=L$. Then for all sufficiently long rings,
$$
              \mathcal A\ge-\kappa L+c_0 D_{\rm err}.             \tag{2}
$$
In fact charge each target cell's possible $2B_n$ loss to
the next wrong cell as in the scalar test, using its own
choice of $B_n$. Every wrong cell with $k\ge2$ has strict
positive excess after this debit. For $k=1$ the excess even
before the singleton penalty is $\nu+\kappa(1+d)$ before
the debit, still positive afterwards. The excess grows at
least linearly for unbounded $k+d$ since the inverse is
uniformly bounded and $\nu+\kappa,\kappa>0$. This proves
(2) with a uniform constant for all these cells. The
all-marker ring has no effective emission. In sectors with
fewer than five markers the bounded row and column counts
of $Y_{\rm eff}$ in the cited test give an $O(1)$ possible
loss with no factor of $L$. The argument works at all large
lengths. Equality with $-\kappa L$ on a perfect periodic
layout, (1), and the pressure inequality give
$|\epsilon+\kappa\tau|\le C\tau t$.

## Excision and comparison between lengths

Here are the inputs to the [excision proof](../marker_order_20261218/EXCISION.md)
and [surface argument](../marker_order_20261218/RINGS.md),
including the changes for this Hamiltonian. Use the rotated
frame, the adjoint lift of (1), $\epsilon_t=-\kappa$, and
error $O(\tau t)$ in place of $O(\tau t^3)$.

* A clean bond now follows the **second** of four maximal
  triples separated by gaps of length $n$, testing the outer
  data neighbours too. Its endpoints are material and data.
  This works also at $n=1$. This test commutes with the lift
  of $4t^{-6}N_1+\mathcal A$. Indeed on its support there
  are at least twelve markers. The exceptional small-count
  blocks have zero test and cannot mix with these sectors.
  Splitting at two disjoint such windows or joining at matching
  cuts preserves every run and the adjacent gap lengths seen
  by each triple. The leading term is exactly additive under
  this identification. Each resulting ring has enough markers.
  An $8b$ window of correct cells contains a clean test.
* The carrier Hamiltonian $H_0$ at a clean cut has no high
  bond, bridge or switch on the projected subspace. A walk
  changes the measured indicators and has zero compression.
  A conversion there can have expectation, bounded by $t$
  times the incident carrier count, including after rejoining.
  For arbitrary cuts the old terms touching the discarded
  region are bounded below by minus a constant per exterior
  carrier, by the row sums and full bridge squares (all high
  penalties on those bonds may now be kept). Inserting two
  zeros creates no high bond, and costs at most $t$ per
  exterior carrier. Measuring any of the indicator tests
  changes $H_0$ only by bounded walks, with a carrier at
  both input and output.
* Use [the local bounds](README.md) (3) and (5) for these
  carrier costs and the remainder, replacing $t^{27}$ by
  $t^{32}$. The rotation error of a local test on $q$ sites
  is $O(t^{14}q)$. The lifted $\mathcal B_t$ costs at most
  $C\tau t$ per measured site or cut. The old diagonal counts
  commute with the measurements and suffice to bound the
  new remainder, which in (5) uses only $N$. In particular
  the cut cost on a branch of probability $p$ in a ground
  state is $O(\tau t/p)$ per fixed test and join. For a
  comparison averaged over many outcomes one uses the
  subnormalized counts. As in [the local cutting argument](../marker_order_20261218/LOCAL.md),
  only labels reaching the operation need to be paid for.
  At range $r$ the affected old sites are within $O(1+r)$
  of the changed region, even if a join brings distant pieces
  together. The exponential weight absorbs the incidence factor.

More explicitly put $s_L=E_L-\epsilon L$. For an interval
$J$ of length $q$ let $P_J$ indicate failure to match **any**
translation of $1110^n$ on $J$. The resulting inequality is
$$
 c_2\tau\Pr(P_J)\le CE+C\tau t(q+2m)+
                 s_L-\min_{1\le r\le q+2m}s_{L-r},               \tag{3}
$$
for fixed sufficiently large flank length $m$ and
$L\ge2(q+2m)$. Indeed search for clean cuts in the middle
halves of the two flanks. On success close and remove the
inner ring, gaining (2) with at least one wrong site on
$P_J$. On failure use the [six-site outer tests](../marker_order_20261218/EXCISION.md#choosing-the-cuts),
inserting two data zeros. This cannot increase the singleton
count. The discarded ring lacks a clean test throughout one
middle half, so (2) pays $c_0\lfloor m/(16b)\rfloor-O(1)$
above the reference in units of $\tau$. This covers the
bounded cost of cutting $\mathcal A$ and testing the outer
sites for large $m$. Equation (1), the bulk comparison and
the preceding estimates give (3) by the unrestricted
variational principle on the exterior lengths.

For the localization bound the only physical moves changing
material are the bounded carrier walks. Thus for any site
set $I$, summing absolute off-diagonal expectations over
moves changing material in $I$ costs
$C(E+\tau|I|)$ by (3) of [the rotation proof](README.md)
on $I^{+1}$ and the two endpoint probabilities. This gives
the required quadratic partition bound in the
[interval criterion](../marker_order_20261218/README.md).

For clarity the [length comparison](../marker_order_20261218/RINGS.md)
now runs as follows. When $s_L\le0$, (1), (2) and the local
estimates bound the expected wrong length in a rotated
ground state by $CtL$. Condition on a clean bond of probability
bounded below and join arbitrarily many such copies. This
gives $s_L\ge-C\tau t$. On a sequence realizing $\liminf s_N$
the last difference in (3) is at most $o_N(1)$ for every
fixed interval. The liminf is finite at fixed $t$ by the
cost of changing closing bonds. Hence the interval criterion
gives arbitrarily small fractional error on large dyadic
intervals except with probability $O_\delta(1/R)$ at length
$R$. For any fixed large multiple $L$ of $b$, use $R\ge4L$:
in a good interval a positive fraction of bonds are clean
both there and $L$ sites later, since each discrepancy spoils
only $O(b)$ tests. Take a translation average and condition
in the rotated state on one such pair. Splitting gives
$E_L+E_{N-L}\le E_N+C\tau t$, hence $s_L\le C\tau t$.
This is uniform in large compatible $L$. For any $s_L\le
c_3\tau$ with sufficiently small $c_3$, (3) now gives the
same interval criterion. Overlapping dyadic intervals of
length between $L/8$ and $L/4$ must have a simultaneous
consistent assignment with positive probability. Primitivity
forces $b\mid L$. This proves item 1, and the Fourier
estimate of the criterion gives item 3.

## Material count and momentum copies

Apply the [integer-height proof](../marker_order_20261218/CHARGE.md)
with increments $bM_i-3$ on bonds. A perfect interior matches
one height template up to an integer shift. Thus (3) and
item 1 give the same fixed positive base cost in units of
$\tau$ for height errors. Each walk through a datum changes
just one height up to a constant and no other physical move
changes any. The localization estimate above therefore works
on the height distances too. On a compatible ring a winding
$bM-3L\ne0$ forces at least one bad interval in the bounded
overlap cover, giving excess at least $c\tau$ as in the
cited proof. Repeat at the two material fields $\pm g_*\tau M$.
The rotation preserves $M$, whose neutral lift is that of
$N_W$. Relative to the perfect density, an added field in
units of $\tau$ changes a wrong cell price by at most
$2g_*(k+d)$ and changes nothing on correct cells. Thus (2)
with the shifted reference still holds for small $g_*$.
The erasure estimate changes by at most $g_*\tau$ per
erased carrier. Taking the adverse sign in the sector bound
proves item 2.

For item 4 use the [exponential criterion](../marker_exponential_20261219/README.md)
in the physical frame. Its local matrix bound was verified
above. For the simultaneous cost take $k$ disjoint bad
intervals of lengths in $[r,4r)$ with $r$ fixed large
compared to $m$ and $L\ge20r$. Keep one if $k<10$, otherwise
every tenth up to $\lfloor k/10\rfloor$ in cyclic order.
There are $k'\ge k/20$ retained, with disjoint flanks.
Perform the proof of (3) on all these at once, leaving
one joined exterior. As in [the simultaneous excision](../marker_exponential_20261219/SIX.md#simultaneous-defects),
each good cut has unchanged incident cell prices. At rough
cuts the singleton comparison holds individually and (2)
applies to each discarded ring. One can first split off
all clean interiors, then cut the remaining ones at bounded
cost per rough cut. The separation leaves unchanged exterior
windows between them. The union of changed regions has size
at most $5rk'$. The local count estimates on its enlargements
use **one** excess $E$, independent of the number of regions.
The surface difference for the single remaining ring is
bounded above by $C\tau t$ by item 1 and the lower bound
on every large length. On simultaneous physical bad support
every retained $P_J$ has probability one. Consequently
$$
                   c_2\tau k'\le CE+C\tau t(1+5rk').
$$
The cost constant can be chosen before $r$, decreasing $t_0$
after fixing $r$. The criterion gives item 4 because its
diagonal momentum maps also commute with both onsite total
charges.

Analytic proof by Codex (GPT-6), 2026-12-19. The use of
earlier arguments is through the estimates specified here.
No independent review or numerical hypothesis.
