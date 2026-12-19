# Four applications of parity seam pairing

**[Proved.]** The [parity seam theorem](README.md) applies as
follows. All chains are one-site translation-invariant Hermitian
nearest-neighbour Hamiltonians before inserting the seam.
The energy window and exponential constants can be chosen
independent of sufficiently small $t$, with the other controls
fixed. For walls $J$ counts cells, for trimers it counts
individual physical sites. There is no need for a scalar
spacing inequality or any Fermi-point test in these results.

## Fixed wall sectors

Take either one of the following on a periodic wall mask
of cell length $n+3$. Include every physical state in that
mask. The parity per cell is $(-1)$ raised to the sum of the
listed microscopic charges in that cell.

* The [eight-state wall](../d8_microscopic_matching_20261207/NORMAL_FORM.md)
  has integer charge $(0,2,-1,1,-1,1,0,1)$. Use the finite
  controls there and $g=t,\lambda=t^5,U=t^{-30}$. One may
  include any real flux $\phi$ for this charge. Inserting
  parity compares $\phi$ and $\phi+\pi$.
* The [seven-state Majorana wall](../d7_majorana_20261218/README.md)
  has charge $(0,2,-1,1,-1,0,1)$ modulo four. Use its physical
  controls and $g=t,\lambda=t^4$. Insertion of the order-two
  element compares twists $j$ and $j+2$ modulo four. No
  continuous charge conservation is used in this case.

Use just the initial wall rotation, respectively the
[three-site rotation](../d8_microscopic_matching_20261207/NORMAL_FORM.md#three-site-wall-rotation)
and the [first wall step](../d7_majorana_20261218/SELECTOR.md#the-first-two-orders-of-the-microscopic-operator).
The triples are disjoint on these periodic masks. Each
rotation preserves the charge on its support. Up to constants
the resulting Hamiltonian has the form
$$
                   H=\sum_i h_i+V,\qquad
             h_i\ge\tfrac12(1-P_i),\qquad h_iP_i=0,
$$
where $P_i$ consists of an unexcited wall and data only.
$V$ has bounded cell range and local norm $O(\lambda)$.
This finite range holds for the exact rotation since it has
one layer. In the seven-state model the B contact with the
next wall is identity on that wall and belongs to the single
cell. Each $h_i$ preserves local parity and $P_i$ contains
only even states.

At either twist use the correspondingly twisted gates of
this first layer. Indeed the whole backward support of
each rotated local term has bounded length. On that interval
the twist is conjugation by the product of onsite charge
phases on the piece across the seam. Gates wholly on
either side are unchanged by local charge conservation.
This proves the twisted identity for the **full** rotated
operator, with the same local norm bound at every twist.

Reset any set $I$ to fixed all-zero data with P walls by
partial trace and replacement. One gains at least
$\langle n_I\rangle/2$ from the single-cell part and loses
at most $C\lambda |I|$ elsewhere. The variational principle
proves (2) of the theorem. Only terms in $V$ can change
cell parities. In a fixed cell dimension and range their
absolute row sums are bounded by a fixed constant times the
norm, so $2|v_x v_y|\le|v_x|^2+|v_y|^2$ gives (3) with
common majorant $C\lambda |I|\|v\|^2$. The conclusions
include the odd-charge gap above the ground of the periodic
mask. Other wall masks are outside this assertion.

## Mobile seven-state trimer

Use the [mobile trimer](../d7_trimer_order_20261219/README.md)
with its stated controls, site parity odd on carriers, and
any additive flux $\phi$ as above. We work directly in the
physical basis. The following elementary estimate also
works for the other parity seam. Let $N$ count carriers,
$K$ high bonds ($CC$ and ordinary carrier followed by $W$)
and $F(I)=\langle N_I+UK_I\rangle$, allocating each high
bond to its starting site. Reset carriers in $I$ to data
zero, leaving the neutral sector unchanged. By (6) of the
[local replacement proof](../d7_trimer_order_20261219/README.md#local-replacement-including-the-boundary-bridge),
the decrease of the carrier part is at least
$c_0 F(I)-C[F(I^{+1})-F(I)]$. All estimates are absolute and
the switch, including across the seam, preserves charges
locally. The remaining source, marker and weak terms cost
at most $Ct^5 |I|$ by their norms. Comparing with the minimum
and summing on $I^{+r}$ with weights $z^r$ for $z$ close to
one gives
$$
                     F(I)\le C(E+t^5 |I|).
$$
This proves the required local cost. A common majorant for
the bridge uses $U\Pr(sW)/2+2h^2\Pr(Ws)/U$ at each bond.
Walks cost at most a constant times the two local carrier
counts. Emission costs $O(t^5)$ times total squared norm
per bond. These are all moves changing the parity pattern,
so the same estimate gives (3). Thus the entire low spectrum
of this unrestricted microscopic chain is exponentially
close at additive fluxes separated by $\pi$.

## Mobile six-state trimer

Use the [six-state trimer](../d6_trimer_20261218/README.md)
with the controls there. The onsite parity is odd on $A,B,X$.
This twist is discrete, without an assumption of a continuous
charge lifting it. Again reset carriers in $I$ to data zero.
Take $F(I)=\langle N_I+U M_I\rangle$ with $M_I$ counting
adjacent carrier pairs wholly in $I$. The
[carrier comparison (4)](../marker_order_20261218/CARRIERS.md#a-local-variational-replacement)
applies to the carrier part in the physical basis with
either seam. For a union of intervals sum over the touching
bonds once. Internal bonds have the same squares, unchanged
large diagonals at an exposed $W$ cancel, and an exterior
carrier is at most twice incident. At cuts the bridges
are bounded at these fixed controls and use only the two
incident carrier counts. The switch $WX\leftrightarrow WA$
does not change the parity pattern.

Here the emission $WW\leftrightarrow XA$ has divergent
amplitude $k=t^{-3}$. For each touching bond use a small
fraction $\xi$ of the adjacent-pair penalty on the $XA$
end, costing at most $k^2/(\xi U)=t^7/\xi$ on the $WW$ end.
The new state has zero such expectation there. An internal
debit is absorbed into the positive $U M_I$, and a crossing
one charged to $F(I^{+1})-F(I)$. The remaining marker and
weak terms have local norm $O(t^7)$. The same weighted
enlargement gives $F(I)\le C(E+t^7|I|)$.
Together with the emission majorant and bounded carrier
walks and bridges this gives both hypotheses also here.

These arguments use fixed physical dimensions and all actual
carrier and wall states. They give a property of the low
spectrum at nonzero coupling, with no new conclusion on a
Virasoro central charge. Codex (GPT-6), 2026-12-19. No
independent review.
