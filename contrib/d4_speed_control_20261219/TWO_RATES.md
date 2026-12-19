# A critical fast chain and twelve slow Majoranas at four physical states

**[Proved, hierarchical leading coefficients.]** In a new
signed four-state model the ten- and twelve-bit active
bands of [the split examples](QUARTER_SPLIT.md) survive
in the presence of a **critical** second chain. Each
chirality has one fast real Majorana at order
$\lambda^{3/2}$ and $n$ slow real Majoranas at order
$\lambda^2$. The active spectrum uses one total parity
and one twist. The velocities are on different scales.
This is a result about two successive splittings of an
unrestricted ring. We make no single-speed or microscopic
CFT assertion. A [separate uniform comparison](TWO_RATES_MATCH.md)
controls the physical ring without restricting it to the
fast vacuum. This yields [physical entropy and two thermal windows](TWO_RATES_LIMITS.md).

## The bond

Use the [quarter construction](QUARTER.md#literal-rule)
at even $n\ge2$, with its strict path, spacing and
ground-frame hypotheses, $g>0$, and the
[short two-column source](SPARSE.md#physical-replacements).
Take $L=(n+4)J$, $J\ge3$. Change the following coefficients.

1. The source columns are $p$ and $r q_*$, where
   $p=(1-i,1+i)^t/2$, $q=(1,1)^t/\sqrt2$ and
   $$
        q_*=\sqrt2 q-u p,\qquad
        u=35902712/212111969,\qquad r>0 .
   $$
2. For any $e>0$ take the [positive critical tuning](BETA.md#exact-tuning-rule)
   $a=49eO/(4\sqrt2\,d_0d_n E)$ there. Use
   $\kappa=1/4-\sqrt\lambda\,a$ as the YX high
   multiplier. The beta term is now
   $-e\lambda^{3/2}(P_{XX}+P_{YY})(X\otimes Y)$.
3. Keep the optional [split term](SPLIT.md#literal-extra-term)
   at order $\lambda^2$ with $T=-2(-1)^{n/2}d_p$.

Take the high limit $U\to\infty$, then $\lambda\downarrow0$
on the entire fixed ring. We specify the two successive
effective Hamiltonians, including the effect of the
spin constraint, before taking large $J$.

## The first band chooses the spin sector

The high elimination is uniform near $\kappa=1/4$ as in
[the derivative calculation](BETA.md#first-derivative-of-the-wall-return).
At order one the other wall label costs $g$. The
order-$\lambda$ operator in the selected multiplets
is scalar. At order $\lambda^{3/2}$ the projected
Hamiltonian is, up to a scalar, exactly the critical
beta chain there. The second column has no matrix
element within the selected wall label at either order.
In full spin coordinates the boundary twist $\chi$
for both species is minus the total data parity.
The alpha modes have zero energy in this coefficient.

We prove that the preferred twist is antiperiodic,
$\chi=-1$, for **every** $J$. Use the odd-even
bidiagonal matrix in [the beta calculation](BETA.md#exact-tuning-rule)
on the whole ring, of size $nJ/2$, with corner twist
$\chi$. Denote it by $M_\chi$, with positive diagonal
and negative cyclic subdiagonal before twisting.
At each $x>0$,
$$
  \det(x^2+M_-^*M_-)>\det(x^2+M_+^*M_+).
$$
Indeed in the sum of squared minors expansion every
proper minor has at most one matching, since the
underlying graph is a single cycle. Only the full
minor depends on the twist in modulus, with determinant
$A-\chi B$ for positive products $A,B$ (equal here).
The integral of the log ratio over $x>0$ gives $\pi$
times the difference of the sums of singular values,
by integrating the scalar identity for each factor.
Thus the antiperiodic vacuum has strictly lower
energy. For either twist the free alpha modes supply
any required parity.

The antiperiodic beta matrix is nonsingular. Its
unique beta vacuum has global beta parity $+1$ in
the convention of [the spin projection](../d4_crossings_20261219/TWO_BLOCKS.md#reference-on-the-suffix).
Turn off all the even links, including the intercell
ones. The determinant stays positive and in the paired
limit the assertion follows on every dimer.
Consequently the first ground space in one origin has
dimension $2^{nJ/2-1}$. It has total tape parity $+1$
and total alpha parity $(-1)^{nJ/2}$. Here parities
are taken on the globally strung Majoranas, grouping
the even number in each cell. The gap of this beta
coefficient above that space is bounded below by
$c/J$. For the antiperiodic excitations this follows
from the single cone and its nonzero slope. For
the other twist the vacuum difference is
$\pi v_\beta/(4J)+O(J^{-2})$ by
[the Fourier calculation (2)](SPECTRUM.md#vacuum-energies-and-the-spin-projection)
with two absolute-value cusps at zero. The strict
finite-size inequality covers the remaining rings.

## The second source column removes a two-turn interaction

Denote by $D_p,D_q,D_*$ the symmetric $2$ by $2$
joint-response matrices with input $p$ and outputs
$p,q,q_*$, respectively, retaining the exterior average
at no contact. The [rational calculation](two_rates.py)
gives
$$
 \begin{aligned}
 D_*&=\sqrt2 D_q-uD_p,\qquad (D_*)_{11}=0,\\
 (D_*)_{01}&=-18081127497/47146339461599,\qquad
 d_*=\det D_*=-((D_*)_{01})^2<0 .
 \end{aligned}
$$
Indices start at zero. In particular the response to
an excited wall contains **no simultaneous turn of
both heads**. The no-contact exterior operator remains
nonzero. We now account for it.

At order $\lambda^2$ before projecting the fast band,
one gets the reduced negative return of the
order-$\lambda$ contact, the direct split term, and
the second Taylor coefficient of the selected wall
return in $\sqrt\lambda$. The last is a scalar plus
a beta link by the same argument as for the first
derivative. The return through order-one excited
states uses $\kappa=1/4$ in both insertions. Terms
changing a wall label have to change it back at the
same wall. The [signed calculation](../d4_crossings_20261219/SIGNED.md#why-the-exterior-term-is-harmless-at-this-order)
for two ordinary insertions and for two exterior
insertions holds before the fast projection. In the
latter case the two exterior involutions commute with
all intervening position tests and path propagators
and square to one, leaving a scalar.

For a **single** exterior insertion paired with an
ordinary insertion in the excited wall channel,
classify the latter by turns.

* With zero turns, every terminal contraction through
  a path energy is scalar times the exterior involution.
  Indeed expand each complementary position projector
  as identity minus the end projector and use the
  [terminal scalar identities](../d4_domain_reader_20261219/PAYLOAD.md#two-extra-clifford-generators).
  After the common parity strings this gives only a
  beta link. It is scalar on the selected fast vacuum.
* With one turn, the product is odd under total tape
  parity and therefore vanishes on compression. Before
  identifying the path multiplets, that parity is
  represented by the product of $Z_cP_b$ over cells.
  It commutes with every path and position projector,
  negates each terminal turn, and negates both exterior
  factors separately. This proves the selection even
  with arbitrary intermediate path excitations.
* Two turns are excluded by $(D_*)_{11}=0$.
  Removing the one-sided parts cannot change this entry.

This argument uses global tape parity. Local beta
parities fluctuate in the fast vacuum, so the earlier
gapped spectator projection cannot be used here.

The remaining slow operator is thus the usual
[signed transfer (13)](../d4_crossings_20261219/SIGNED.md)
with
$$
                \eta=-r^2d_*/d_p .
$$
Here the full-string link has multiplier $-2d_p$.
The split term is unchanged. The twist is antiperiodic
and the total alpha parity is as above. Changing
to the sign convention (4) of [the split calculation](SPLIT.md#exact-compression-at-any-even-length)
moves a factor $(-1)^{n/2}$ per link into the twist.
The infinite momenta shift by $\pi$ if $n/2$ is odd,
preserving the speeds and independence with $\pi$.
At fixed $J$ the compression to the fast ground space
is justified by its positive gap in its coefficient.
The first omitted energy terms are $O_J(\lambda^{5/2})$.
## Certified ten- and twelve-bit instances

Use the corresponding [rational split controls](QUARTER_SPLIT.md)
and $r=2\sqrt{d_q/d_*}$, where $d_q=\det D_q<0$.
This reproduces the previous signed weight exactly.
The $n$ positive active angles remain independent
with $\pi$ and the active speed ratio stays below
1.00006. The extra real mode is commensurate. With
$e=1$ the [interval values](two_rates.txt) are

| $n$ | $a$ | fast speed in units of $\lambda^{3/2}$ | slow minimum in units of $\lambda^2$ |
|---:|---:|---:|---:|
| 10 | 8.66235915 | 0.35880990 | $7.3420\,10^{-56}$ |
| 12 | 8.66239835 | 0.30479510 | $9.1148\,10^{-78}$ |

There are still 19 reversible pairs, eight diagonal
bond positions and a group field only for the second
example. The extra column's two entries have equal
modulus about 3.363 relative to the unit first column.
The high exchange $U/2$ compared to the unit walk
and the small data transitions remain after removing
constants, telescoping and common scale. With the fixed
choices of prices, columns and $e$, there are $n/2$
variable path and wall coordinates, $t$ and two scales,
and one extra control $a$ fixed by the critical relation.
Allowing $e$ to vary adds one more. The required
precision and separation of speeds are substantial.

Run `python3 two_rates.py` with
[python-flint](requirements.txt) for the cancellation
and fast and slow velocities, about ten seconds. With NumPy,
`python3 two_rates_dense.py` separately [checks](two_rates_dense.py)
the complete excited-wall return through the two-bit
path matrices and the fast projection on three- and
four-cell spin rings. The centered slow error is below
$10^{-12}$, while keeping the old column in this
new schedule leaves a mixed term above $10^{-8}$.
For the active roots use the [split verification](QUARTER_SPLIT.md#verification).

Codex GPT-6, 2026-12-19. No independent review.
