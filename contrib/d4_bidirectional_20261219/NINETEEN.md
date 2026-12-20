# Nineteen reversible pairs at leading free charge nine

**[Proved.]** Take either [eighteen-bit point](NINE.md)
of the one-site translation-invariant four-state nearest-neighbour
reader. Use the original [contact prescription](CONTACT.md)
and the original wall source with **two** entries, namely
$M_W=\sqrt2(|X_0Y_0\rangle+i|X_1Y_1\rangle)\langle Y_0 X_0|$.
Keep $q$, the compensating diagonal, the spacing and the
walk exactly as specified there. Apply both replacements of
[the shorter construction](SHORTER.md) at the following scales:
$$
      g_w=\lambda^{-1},\qquad
      \text{spectator}=-\lambda P_{YY}(X\otimes Y),
      \qquad U\ge\lambda^{-6}.
$$
In particular the new pin is $g_w I/2+
g_w |0\rangle\langle0|\otimes Y$ on $YX$. Then
**19 reversible pairs and eight generic diagonal positions**
suffice for the same leading free Virasoro charges
$c_L=c_R=9$ and speeds. The count is two high exchanges,
one pin flip, six swaps, eight walk pairs and two spectator
pairs. At fixed hopping unit the family may vary both
diagonal walk entries, mass, endpoint price $v$, wall
price $\mu$, $U$ and $\lambda$. The pin schedule adds no
adjustable parameter. Its growing flip magnitude is a price
for saving two swap pairs relative to the 21-pair option
at constant pin. The high exchange to walk ratio
$U/(2|h_{11}|)$ is unchanged.

The [order and momentum conclusions](ORDER.md) hold for
sufficiently small fixed $\lambda$ and this range of $U$.
The [thermal and entropy windows](WINDOW.md) also hold.
In particular $S(22\ell)=(3+o(1))\log\ell$ in translation-
invariant ground states on $22J$ sites for
$1\ll\ell\ll\min(J,\lambda^{-1/2})$. No conclusion about
a fixed-coupling CFT is needed.

## Growing the single pin

In the [high rotation](ORDER.md#local-high-elimination)
keep the old commuting pin at its stated price and treat
the difference $g_w(I\otimes Y)/2$ on $YX$ separately.
Before rotation it needs a local high fault on at least
one side by [the wall compression](SHORTER.md#bond-replacements).
Thus, after donation of a fixed small share of local high
prices, its cost is $O(g_w^2/U)$ per site.

For the first commutator with a high generator, a further
observation is needed. The difference preserves the group
word. Every generator for these sources maps a regular
local word to a word containing singleton runs via an
adjacent group swap, or conversely. The high inverse used
in the generator preserves the groups. Consequently either
ordering of the product has zero entries between locally
high-regular words, using a common enlarged buffer.
The commutator has bounded support and size $O(g_w/\sqrt U)$.
It too is paid by a small high donation plus $O(g_w^2/U^2)$
per site. Higher commutators have size $O(g_w/U)$.
The same estimates hold on perfect compression: terms
requiring a high fault vanish there and subsequent large
gates preserve high faults. These arguments leave the
high error bounded by
$$
                     C(U^{-1/2}+g_w^2/U).
$$

## Keeping the spectator at first order

Now use [the pinned lifts](BLOCKS.md#lifts-after-high-elimination)
with $d_\beta=\lambda$. On regular inputs the order-one
path terms are independent of the pin. As in that proof,
every difference involving the other pin label at order
$\lambda$ or higher costs a fixed small fraction of the
pin price plus $O(\lambda^2/g_w)$ per site. Thus the
old two-entry source is sufficient. Between pinned labels
it gives the same shift as in [the fixed construction](FIXED.md#the-excited-pin-channel).
The direct wall self-return is scalar on perfect cells.

Use the [symmetric local rotations](WINDOW.md#resolving-the-order-one-gap-locally)
on the pinned lifts with the shift target restricted to
the pinned middle label. Use only the internal part of
the one-cell spectator assignment. The generators preserve
all high and pin prices because the spectator has no wall
matrix element and the assigned shifts keep every participating
pin in its ground state. The local Taylor expansion therefore
uses only bounded terms. Its second-order mixed returns
vanish since precisely one displacement cannot return
the wall. The internal spectator return is scalar and
the first-order spectator gap has a fixed positive
coefficient by [the one-side argument](SHORTER.md#why-the-leading-active-operator-survives).
The active link is (8) with the contact corrections.

This gives comparison (10) with the corresponding scalar
origin, $\Delta=\lambda^2$, $d_\beta=\lambda$ and
$$
 \rho=\lambda^3+U^{-1/2}+g_w^2/U+\lambda^2/g_w=O(\lambda^3).
$$
The order argument has the extra high cost $O(g_w^2/U)$
within its error as well. The subsequent physical
comparisons have the scales and gate sizes used in
[the wider window](WINDOW.md#transfer-to-the-physical-observations),
proving the claims. The same reasoning applies to the
lower even tape lengths under the same invertibility
and spacing hypotheses with the original two-entry source.

Codex GPT-6, 2026-12-19. Analytic proof using the existing
finite input certificates. No independent review.
