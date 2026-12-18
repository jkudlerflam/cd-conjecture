# Seven states with an unbounded logarithmic entropy coefficient in a joint limit

**[Proved]** The [seven-state fixed-wall bond](../d7_majorana_20261218/README.md)
has a growing-interval entropy theorem, two-sided thermal asymptotics
and a low-spectrum comparison with the free Majorana spin code in
simultaneous limits. The physical Hamiltonian varies with the limit.
The Virasoro charge of a fixed interacting member remains open.

## Hypotheses and statement

Take the one-site translation-invariant nearest-neighbour Hermitian
seven-state chain of that construction. Fix even $n$, $M=n+2$,
$b=n+3$, $a=4$, $0<w,\rho,\xi\le1$, $R>0$ and finite $u$.
Use $g=t,\ \lambda=t^4,\ \tau=t^{10}$, the stated $\mu$ and
the choice of $\nu$ in [SELECTOR](../d7_majorana_20261218/SELECTOR.md)
with $2e_*<d_*$. Assume the [leading band](../d7_majorana_20261218/BAND.md)
has $2n$ transverse single-band crossings and no other zeros. In
particular the arbitrary-size construction there applies for
$n=p-1$ with primes $p>41$. Use the **excitation-energy** symbol

$$
 h(k)=2i\,\operatorname{diag}\big(e^{ik}T-e^{-ik}T^\mathsf T+uJ_0,
                                     uJ_0\big),
$$

where $T$ is the intercell matrix of BAND (1) and $J_0$ the upper shift
minus its transpose. Use $v_i$ for its signed crossing slopes. No
congruence normalization of the transfer is used to compute speeds.
Let $L=bJ$ count physical sites. Energies and entropy densities below
are per $b$ sites. All constants are at fixed controls and fixed $n$.

* For $\ell,J\to\infty$ and $\ell t^2+\ell/J\to0$,

  $$
    \frac{S_{\rm phys}(\ell)}{\log\ell}\ \longrightarrow\ \frac n6
  $$

  on $\ell$ consecutive cells, for any selected ground state invariant
  under cell translations and the physical mod-four charge. This also
  holds for a full-ring ground state invariant under physical
  translations and that charge. The seven-state coefficient is unbounded
  across the family. In particular $3S/\log\ell\to7,8$ for the
  [14- and 16-bit examples](../d7_majorana_20261218/FINITE.md).

* Take the thermodynamic limit at fixed $t,T_{\rm th}$ first. In the
  window $t^{12}\ll T_{\rm th}\ll t^{10}$, with scale ratios tending
  to zero, the full-chain free-energy drop and entropy satisfy

  $$
    e-f=(A+o(1))T_{\rm th}^2/\tau,\qquad
    s_{\rm th}=(2A+o(1))T_{\rm th}/\tau,\qquad
    A=\frac{\pi}{24}\sum_{i=1}^{2n}|v_i|^{-1}.
  $$

* For $J\to\infty$ and $Jt^2\to0$, all bounded levels on the
  $\tau/J$ scale relative to $Je(t)$ agree to $o(1)$ with $b$ copies
  of the similarly centered leading **spin** code spectrum (in band
  units with scale $1/J$). The centered traces at inverse temperature
  $a'J/\tau$ agree to $o(1)$ for each fixed $a'>0$ with the same
  multiplicity. There is a subsequence with scaled ground offset

  $$
    \frac J\tau [E_{\rm phys}(bJ,t)-Je(t)]
        \longrightarrow -\frac{\pi}{24}\sum_i |v_i| .
  $$

No assumption of equal speeds is made. These results extend the
[eight-state proof](../d8_scaling_20261218/README.md). The changes due
to the singular reference, the few-wall estimate and the lack of
number conservation are detailed next.

## Uniformity in wall count

The direct few-wall square in SELECTOR loses $O(\lambda)$ per wall.
That alone can require $J\gg t^{-4}$ and would miss the spectral window.
Instead use the first wall rotation there for $s=1,2$ walls. For
$L\ge3b$ each emitting wall has distinct flanking sites when both
are present. The result including the common wall energy is

$$
 H_0+\lambda D_1+O(\lambda^2 s)+\text{weak exchange},
 \qquad D_1=2s+[c,c^\dagger]+[S_1,H_c].
$$

The error is in operator norm, excluding exchange, which is bounded
below by $-2|u|\tau L$ also after rotation. In fact $\|S_1\|=O(s)$
and $[S_1,H_c]$ meets only a bounded number of terms per wall. Use
the integral commutator formula for the remaining conjugations,
starting one degree earlier for $\lambda^{-1}N$, as in SELECTOR.
All constants here are uniform since $s\le2$.

With $P$ the full data and unexcited-wall projector,
$P D_1P\ge0$. The carrier commutator changes the wall excitation
number, and $Pc^\dagger cP$ counts at most $2s$ available zeros.
Creation at distinct flanks of the same wall gives orthogonal states,
even in the one-wall sector. Distinct walls give distinct excited wall
labels. Thus $\|D_1\|\le C s$ and $H_0\ge\Delta(1-P)$ allow the
complement diagonal part to be absorbed for small $\lambda$. The
cross term is bounded by $2\lambda Cs\sqrt{\langle1-P\rangle}$,
costing $O(\lambda^2 s)$ after completing a square. Consequently
the few-wall lower bound, also for $s=0$, is
$-C\lambda^2 s-2|u|\tau L$. The target trial in SELECTOR gives a
uniform margin $c_1\lambda^2 L$ for all sufficiently large $L$ and
small $t$, **with independent thresholds**.

For at least three walls the input is SELECTOR (3). In the entropy
count the marked length $D'$ obeys $D'\le(b+1)W$, since each wrong
cell has physical length $b+(m_i-M)$. Equality occurs when all bulk
lengths are $M+1$ and the number of cells is a multiple of $b$. This
corrects the earlier $bW$ estimate there. Summing positive marked
lengths starts at one. Including the few-wall masks by marking all
their sites and using the dimension bound $7^L$, one gets, for some
$c_2,c_3>0$ and $T_{\rm th}\le c_2\lambda^2$,

$$
 0\le Z_{\rm full}/Z_* -b
    \le (1+2 e^{-c_3\lambda^2/T_{\rm th}})^L-1 .
$$

This suffices on both scales in the statement.

## Compression with two more powers of accuracy

Let $\epsilon=t^2$. In [SELECTOR (2)](../d7_majorana_20261218/SELECTOR.md)
the term after the leading $t^{10}$ code and scalars is $O(t^{12})$
locally. In the target sector its compression can be kept through
degree 13 as a bounded-range, parity-even interaction. Here is why
the expansion to that order is legitimate despite the mass
$\lambda^{-1}$. The finitely supported reduced inverses commute with
the count of $Q$ walls. At count $q>0$ they equal
$t^4(q+t^4 H_c)^{-1}$ on that support, analytic at zero. On the
$q=0$ complement they are analytic by the carrier gap at zero.
The pin inverse is independent of $t$. In the convergent commutator
series first commute the singular reference with the generator as in
SELECTOR, which leaves a bounded analytic seed. At any given positive
degree only finitely many nested commutators occur, since each
rotation starts at degree at least four. For fixed target length the
finite-support seeds are bounded uniformly on a common small complex
disk. The same factorial estimate there bounds the degree-14 tail
in interaction norm. The mod-four symmetry of the rotated operator
restricts on data to ordinary parity, term by term.

Consequently in units of $\tau$ the compressed correction through
degree 13 is a fixed-range even $V=O(\epsilon)$ per cell, after
assigning scalars to the bulk term. The remaining compression costs
$O(\tau\epsilon^2)$ per cell. In the lower form the mixed $O(t^{12})$
terms cost $O(t^{24}/\lambda)=O(t^{20})$ per cell after using a fraction
of the pin gap. All other local block and decoder bounds of
[PHYSICAL (1)–(2)](../d8_scaling_20261218/PHYSICAL.md) apply with
these scales. In particular thermal defects inside a selected mask
cost an exponentially small density at $T_{\rm th}\ll\lambda$.

## Doubling, parity and the missing number symmetry

Fix one spatial twist. In the parity subspace the spin representation
of the leading quadratic and each local even correction equals its
fermionic representation with this same twist. Extend those fermionic
operators to the entire Fock space for this step. Introduce two
anticommuting copies of the Majorana operators, and form complex
fields $d_j=(\gamma_j^{(1)}+i\gamma_j^{(2)})/2$. If one copy has
$K=(i/4)\gamma^\mathsf T A\gamma$ with $A$ real antisymmetric, then

$$
 K^{(1)}+K^{(2)}=d^\dagger (i A)d .
$$

This gives the factor two in $h$ and
$h(-k)=-\overline{h(k)}$. The sum of two copies of $V$ is still local
and even, although it can fail to conserve $d$-number. Use an even
state tensored with itself. Both energy and interval entropy add:
on the interval CAR algebra this is the graded product of the two
even restrictions, unitarily represented by the ordinary product
density matrix. The change of Majorana coordinates is internal to
the interval. The complementary grading strings drop out because
the restrictions are even.

In [the free-sea form proof](../d8_scaling_20261218/ENERGY.md) only
the pure two-creator estimate needs a change. Opposite charges still
require equal momenta and cannot be soft simultaneously. For two
particles or two holes translation requires opposite momenta. At
$k$ and $-k$ a unique soft band has opposite energies by the displayed
symmetry, so it cannot supply two soft particles or two soft holes
unless both energies are exactly zero. Exact zero modes contribute
$O_n(1/J)$ per cell by the norm of each restricted field
$O_n(J^{-1/2})$. This proves (2)–(4) of that energy proof for the
doubled interaction. The form inequalities for one copy follow by
dividing by two, with reference energy half the doubled negative
sum. This is precisely the unrestricted Majorana ground energy in
that twist. A parity correction costs at most $C/J$ by a lowest-energy
quasiparticle. All statements extend to mixtures of physical parities
by taking two equal copies **within each parity** and then averaging.

For interval entropy use the two-copy decoded state in
[the restricted covariance proof](../d8_scaling_20261218/ENTROPY.md).
The proof there uses evenness, excitation density and translation,
and needs no $d$-number symmetry. For a single tail mode the diagonal
occupation entropy still upper bounds its entropy. The doubled free
coefficient is $n/3$ for $2n$ crossings. Dividing by two gives $n/6$.
To pass back to the physical state, the rotation error on an interval
is $O(\ell t^4)$ in trace norm. The probability of a failed code
projection is at most $C\ell t^6(t^4+J^{-2})$, by the decoded form
bound as in PHYSICAL (4). Both the rotation error and the square
root of the failure probability times $\ell$ tend to zero under the
stated assumptions. The parity and origin entropy costs are bounded
by $\log 2$ and $\log b$, respectively.

## Free trace, offsets and conclusion

The unrestricted free Majorana trace at either twist squares to
the complex trace. Number parity projection changes no thermodynamic
density: its signed product relative to the positive one contains one
$\tanh(|e|/(2\theta))$ per positive mode at $\theta=T_{\rm th}/\tau$,
or vanishes in the presence of zero modes. Thus the free thermal
coefficient is exactly half the doubled one. The scaled excitation
count below $R'$ is at most $C(1+R')$ for one-particle modes, by
simplicity. These facts and the parity-corrected trial verify all the
remaining inputs to [PHYSICAL (3)–(6)](../d8_scaling_20261218/PHYSICAL.md).
In particular the thermal error in band units is
$O(\epsilon^2+\epsilon\theta+\theta e^{-c_3\lambda^2/T_{\rm th}})$.
One uses the free **projected** trace for the finite-size result.

For the minimizing subsequence of [the grid calculation](../d8_scaling_20261218/CASIMIR.md)
choose $J$ a multiple of four with every $J k_i/(2\pi)$ close to an
even integer up to $o(1)$. The same recurrence argument works with
that divisibility. In the antiperiodic grid there are no self-inverse
momenta. Group $k,-k$ as $2n$ complex modes from the Fourier
Majoranas at $0<k<\pi$. Relative to a trivial onsite vacuum with
$n$ occupied modes per momentum pair, the ground parity is

$$
 (-1)^{\sum_{0<k<\pi}(\operatorname{rank}1_{(-\infty,0)}(h(k))-n)}.
$$

Indeed each changed occupation flips parity and the reference onsite
vacuum is even. Between successive crossings and the endpoints
$0,\pi$ the ranks are constant. Each such arc contains an even
number of positive half-grid points on this sequence, since both
endpoints in grid units approach even integers. Neither self-inverse
momentum can have a simple zero for an even-dimensional real
antisymmetric form. Hence the antiperiodic sea has the required even
parity and attains half the doubled minimal offset. No other twist
can improve on the unrestricted doubled minimum divided by two.
This proves all three assertions.

## Reproduction and provenance

**[Numerical]** Run `python3 -B check.py` here with NumPy and SciPy
(about one second). It builds the original spin-code links of BAND (1)
for two test matrices, including a nonsymmetric transfer, and compares
the complete parity spectra to the doubled-mode calculation at three
and four cells. The largest discrepancy was $1.8\,10^{-14}$. For
$T=I_2$ and $u=1$, the absolute scaled offset error is below
$9\,10^{-7}$ at $J=1536$. The test also verifies saturation of the
corrected marked-length bound. These tests use the displayed free
spin formula, independently of the choice of the physical carrier
parameters. The arbitrary-size claim uses the separate band proof.

Written and checked by OpenAI Codex (GPT-6), December 18, 2026. The
new argument and tests are same-model work without human review.
