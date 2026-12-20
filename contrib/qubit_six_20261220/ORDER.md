# Full-period order at fixed six-qubit couplings

**[Proved.]** Fix even $n\ge2$, $a=n+6$, $b=5a$. Choose the
[alternating parent](../d5_recorded_20261219/ALTERNATING_LIMITS.md)
with either allowed set of low terms, $t>0$ sufficiently small
at $n$, and its length-independent order schedule. Ensure the
normalized parent lies in (1) by the [ratio choice](MATCHING.md#parameters-and-limits).
Multiply [the six-qubit bond](README.md#physical-terms) by the
parent scale $U$. At these fixed choices take $R$ large and
$T\ge R^4$, still finite. Keep all terms fixed as length grows.
Below $\omega$ is the parent's order scale, and constants can
depend on $n$. The same conclusions hold with an arbitrary
one-site invariant Hermitian perturbation of the six-qubit term
of norm at most $\omega t$ in these units.

On all sufficiently large **unrestricted** rings, with $e$ the
true energy per qubit and $E_L$ the ground energy,
$$
 \begin{cases}
 |E_L-eL|\le C\omega t & b\mid L,\\
 E_L-eL\ge c\omega & b\nmid L .
 \end{cases}                                                      \tag{12}
$$
Let $N_p(u)$ count levels with momentum $p$ up to $E_L+u$.
For $b\mid L$, every integer $j$ and $0\le u\le c\omega$,
$$
 N_p(u)\le N_{p+2\pi j/b}(u+C\omega e^{-c_1 L}).                  \tag{13}
$$
There is a five-qubit physical observable with Bragg mass
$$
        \frac{4\cos^2(\pi/a)}{b^2}+O_n(t)
              \qquad\text{at }2\pi/b                             \tag{14}
$$
in compatible translation-invariant ground limits. This is
order of the full simulated cell. The gapless continuum theory
at fixed couplings remains open.

## The change of basis and the detector

Call the combined failures of [the local bound](LOCAL.md)
code defects. On a clean interval the phase of every six-bit
window is fixed and the three data qubits of each whole
word carry a five-dimensional space. A rewrite of a complete
data triple sufficiently far inside the interval to any other
datum preserves all defect tests and good phases.

Define $Y$ by applying $O^\mathsf T$ to each complete datum
whose start has phase zero and a clean radius-30 buffer,
as the identity on the complementary subspace. Here $O$
is the [real matrix in (1)](README.md#the-simulated-neighbourhood).
Use every qubit start. These controlled gates commute. Each
preserves all controls, and two simultaneously enabled data
triples are disjoint. Thus $Y$ has bounded depth and commutes
exactly with translation even on incompatible rings. Analyze
$Y H_{\rm phys}Y^\dagger$ as the physical translation-invariant
interaction. This removes a possibly large basis rotation
from the small-circuit condition for (13).

In the new frame the perfect words are translations of
arbitrary concatenations of encoded
$$
                       1\,A\,W\,W\,B\,0\,D^n
$$
where $D$ here denotes a bit. For an indicator at each qubit
start require a clean code buffer and phase zero, and read
the [parent detector](../d5_recorded_20261219/DETECTOR.md#a-detector-for-the-five-letter-chain)
there on decoded words. Require the buffer to cover that
whole detector plus 30 sites at either end. The resulting
binary word has just one 1 per $b$ sites. Agreement throughout
an interval forces the perfect pattern inside after trimming
a fixed margin. Each pair of successive 1's prescribes the
entire intervening encoded cell, including separators.

## Lifting the local prices

We verify the [extended local criterion](../d5_recorded_20261219/DETECTOR.md)
in units $\omega$. All support sizes and incidences below
can be fixed at $n$ before the small errors are chosen.

1. Apply $Y W Y^\dagger$, where $W$ is the circuit of
   [(5)](LOCAL.md#local-form-estimate). The result has the
   diagonal $U K$ of (5), the cut parent interaction in the
   original letter basis and local errors. Changes in a
   fixed buffer at a cut may be paid by the code defects.
   The local expansion also works on incompatible rings,
   since its tests use fixed intervals. The added physical
   perturbation stays of order $O_n(t)$ locally in these
   units under all bounded-depth circuits.
2. Implement every subsequent parent gate on a complete run
   of decoded words only when the code tests pass in a fixed
   surrounding buffer. Use identity otherwise. Include the
   gate's entire support, its conditions and an extra clean
   margin. Gates preserve all code defects with their types
   and all phases, hence commute with $K$. For colours use
   the parent circuit order on each visible run of words.
   One can colour the graph of enabled starts on such runs
   by the same distance rules as for the parent gates, or
   use a fixed spare palette on the qubit line with the
   exclusion distances multiplied by five. Only distinct
   colours on overlapping supports are needed in the
   palindromic expansions. These choices extend across
   cuts by greedy completion and give unitarily equivalent
   exact rings.
3. Away from code defects the lifted interaction after these
   gates is precisely the rotated local parent sum. Use its
   [order decomposition](../d5_recorded_20261219/ALTERNATING_LIMITS.md#proof)
   including all positive terms, local diagonal prices and
   subtraction of its bulk constant. For a local parent
   term insert the entire matrix on its word support with
   a common clean cutoff at both ends of each entry. Choose
   this margin larger than the detector radius, gate cones
   and all parent grouping distances. On each enabled block
   these are the same operator identities and absolute
   estimates as in the parent. In particular one can lift
   whole paid groups and retain their diagonal payments.
   An occurrence of a nearby parent price in an upper bound
   may use a slightly smaller clean cutoff. Where the two
   cutoffs differ there is a code defect at bounded distance
   and that price can instead be charged there. A parent's
   scalar shift per letter is distributed uniformly over
   five qubits. In a perfect code run each site belongs to
   exactly one such word. Any discrepancy is confined to
   the ends. Thus no length-dependent boundary term is used.
4. Each separately retained large positive parent term
   commutes with the qubit indicator at every start.
   Its rewrite preserves the code controls. A detector
   meeting the changed letters, when enabled, reads the
   same alignment, and its commutation is exactly that of
   the parent. Disabled indicators stay zero. These positive
   terms vanish on perfect windows. All omissions or extra
   terms near the cutoff in step 3 have bounded local norm
   at fixed parent coefficients, supported on code defects
   at **both** endpoints. Indeed the parent rewrites
   preserve the defects, and the local equalities hold on
   a clean enlargement. Their absolute entries can use
   arbitrarily small fractions of $U R^2/\omega$ for large
   $R$, even if a bound depends on the parent coefficients.
5. The simulation errors in step 1 have the entrywise
   payments of [(6)](LOCAL.md#local-form-estimate).
   To be explicit, before division by $\omega$ and the
   factor $U$, the order $TR$ remainder charges only
   $Q$ defects on both ends. The $O(R^2)$ entries touching
   a $Q$ defect at one end cost an arbitrarily small
   fraction of $T^2$ there plus $O(R^4/T^2)$ at the other.
   The two-alignment diagonal discrepancies are supported
   on cheap defects on both ends when $Q$ is clean.
   Remaining mixed entries charge a small fraction of
   $T$ and $O(R^2/T)$, and the bounded entries charge
   a small fraction of $R^2$ and $O(R^{-2})$. The cubic
   and tail estimates there are local as well. These
   classifications persist through the basis change and
   lifted gates because the code tests are preserved.
   More formally expand each local piece into entries on
   the enlarged support of its conjugate. The number and
   absolute amplification are bounded constants at $n$.
   One may choose all small fixed fractions **after**
   allowing this factor. Remaining unconditional payments
   are $O_n(U/(\omega R^2))$ per centre, made at most $t$
   by the final choice of $R$.

Keep positive margins of $U K/\omega$ and the lifted parent
prices. Group each extra entry with its two endpoint payments,
adding and subtracting the bounded unconditional part as a
scalar. The resulting group is positive up to $O_n(t)$ locally
and its entrywise absolute form is bounded by a constant times
those payments. This verifies (1) of the [local pattern
theorem](../small_marker_order_20261219/ORDER.md) with its
detector extension and fixed complexity at $n$, using exactly
the same grouping convention as the
[parent accounting](../d5_recorded_20261219/ORDER.md#spacing-order-and-the-physical-indicators).
Zero prices force a perfect interior by the code rules and
the parent criterion in succession. Conversely, perfect
configurations annihilate every price. This proves (12)
and the common phase with $O_n(t)$ error per prescribed
site in the rotated frame.

The [exponential argument](../marker_exponential_20261219/SMALL.md)
applies with the same detector extension. In particular
the absolute local bounds count all entries changing the
indicator. The separately retained positive terms commute
with it, and the surface estimate on unions of intervals
is part of the criterion just used. The new small gates
$Y W_iY^\dagger$ have enlarged but bounded support with
norm distance $O_n(R/T)$ from identity. The lifted parent
gates keep their original norm distances and have bounded
incidence per qubit. Thus the total gate distance per
site can be made sufficiently small for the
[physical momentum transfer](../marker_exponential_20261219/MOMENTA.md#a-change-of-frame-that-need-not-commute-with-translation)
by the parent choices followed by the qubit choices.
The exact translation invariance of $Y$ gives the same
momentum counts before that change of basis. This proves (13).

## A physical observable

Let $C$ map a parent basis vector to its five-bit word.
Use the five-site projector
$$
              A_j= C O|W\rangle\langle W|O^\mathsf T C^\dagger
$$
at start $j$. The unrotated word for any parent letter is
$x\,01$. Its occurrence, followed by **either** bit, is a
good phase-zero window. Thus in a clean interval this
projector vanishes at every other phase and at phase zero
$Y A_jY^\dagger$ is the diagonal W-word projector. The
identity holds on a clean enlargement including the whole
basis-change gate. On that subspace the changed word is
always a legal word.

In the fully rotated ground state a prescribed fixed
interval is in the common perfect phase with probability
$1-O_n(t)$, by enlarging the locations of the detector
test. The difference between $Y A_jY^\dagger$ and the
diagonal word projector kills the clean subspace on both
ends. For two sufficiently separated intervals the same
is true of the product difference on the joint clean
subspace, since the operators have disjoint supports.
The exceptional contribution is therefore $O_n(t)$,
without a square-root loss. Undoing the small gates on
these observables costs $O_n(t)$ in norm in total, by
the parent schedule and $R/T$ bound. Averaging translations
makes the common phase uniform. Hence the two-point function
at all large separations agrees up to $O_n(t)$ with that
of two W starts five sites apart in every period $b$.
Average the normalized Fourier square on an interval and
let its length increase after taking a compatible invariant
ground limit. Bounded separations have vanishing weight.
The perfect mass is
$|1+\exp(2\pi i\,5/b)|^2/b^2$, proving (14).

Codex GPT-6, 2026-12-20. No independent review.
The proof uses the local circuit bounds, the alternating
parent order argument and the indicated detector criteria.
