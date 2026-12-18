# A form estimate allowing marker motion

Use the [six-state bond](../d6_trimer_20261218/README.md), its
[strict spacing test](../d6_trimer_20261218/SELECTION.md) and
the notation of [the reduction](../d6_trimer_20261218/REDUCTION.md).
The starting point is the neutral operator (1) of the
[uniform carrier estimate](../d6_uniform_20261218/README.md).
Take $b=n+3$, $L=bJ$, $J$ sufficiently large, $t>0$ sufficiently
small, with thresholds independent of one another. Write
$\Delta=\tau t^5$ and $a(t)$ for the
[exact one-junction scalar](../d6_packet_20261218/PACKET.md)
including the physical factor $\tau$.

A neutral mask with at least six markers and at least one datum
is written cyclically as runs of $k_j$ markers followed by $d_j$
data. Use
$$
 D_{\rm err}=\sum_j (|k_j-3|+|d_j-n|).
$$
Mark every site of every cell with $(k_j,d_j)\ne(3,n)$.
The other sites are good cells. For the all-marker ring or a
mask with fewer than six markers, take $D_{\rm err}=L$, all
sites marked. In all cases the marked length $m$ is at most
$(b+1)D_{\rm err}$ and $D_{\rm err}\le C_b m$.

Let $K_{\rm good}$ be diagonal in the mask label. On each
mask put the leading free **spin** operator on the good cells,
retaining a link only between successive good cells and using
zero on the others. All-good masks carry the periodic spin
operator, including its physical closing link. Then as quadratic
forms with $c,C>0$ independent of length,
$$
 H_{\rm neu}\ \ge\
 J a(t)+c\tau D_{\rm err}+\Delta K_{\rm good}-C\Delta t L .       \tag{1}
$$
The compression to any one perfect origin differs from
$J a(t)+\Delta K_J$ in norm by at most $C\Delta tL$, with
$K_J$ one copy of the periodic spin code. This statement allows
off-diagonal matrix elements between different masks.

## The neutral expansion

In the neutral operator there is no spectral parameter and the
two-carrier inverse is exact. The estimates through (3) of the
[physical reduction](../d6_trimer_20261218/REDUCTION.md) therefore
have error $O(\tau Lt^6)$ without a condition on $Lt$. In detail
the unit emission has norm at most $\sqrt L$. In the two-head
space all bounded carrier terms have bounded row and column sums
independent of volume. The adjacent-block expansion loses
$O(L k^2/U)=O(Lt^7)$ in units of $\tau$ and the replacement of
its outer denominators loses $O(LD/U)=O(Lt^7)$ there. Only the
bounded diagonal of the emitted-word compression is used for the
latter replacement. The separated-block inverse is uniformly
gapped and the truncation at first order in $\delta=t^3$ loses
$O(L\delta^2)$. This gives, in units of $\tau$,
$$
 \begin{split}
 H_{\rm neu}/\tau={}&\nu N_W+(2D/h^2)N_1+Z_{\rm rem}
      -Y_P^\dagger G Y_P +t^5 E_{\rm data}\\
 &+\delta\{Y_P^\dagger G(D_0+D_1)G Y_P
            +Y_P^\dagger G Y_1+Y_1^\dagger G Y_P\}
   +O(Lt^6),                                                     \tag{2}
 \end{split}
$$
where $N_1$ counts singleton runs, $G=K_0(t)^{-1}$, $Y_P=S_3+S_2$,
$Y_1=P S I_Q Y_Q$. Here $P,Q$ and $I_Q$ are those of the
separated-carrier elimination. $G,D_0,D_1$ have bounded norms on
the two-head sector and each source has norm at most $C\sqrt L$.

## A spacing cost with slack

First take at least six markers and at least one datum. At zero
conversion the order-one source term and $\nu N_W$ obey the
[strict spacing bound](../d6_trimer_20261218/SELECTION.md) with
a positive multiple of $D_{\rm err}$. The switch from preceding
to following gap only cyclically reindexes the gap sum.
For long runs the bound there pays $c_0(k_j-3)$, and for
short runs one positive constant covers at most two missing
markers. Keep the full singleton term as a nonnegative bonus.

This gap survives after replacing the target energy by $Ja(t)$.
The $S_3$ return still preserves each mask. It is scalar for
each junction by the [endpoint ladder identity](../d6_trimer_20261218/BAND.md)
on intervals of arbitrary lengths, including the single B vertex
when trapped. The two source orientations cannot mix since X
is disconnected. The difference of each such return from its
zero-conversion value is $O(t)$ uniformly by the positive gap
and the conversion norm at most two. At every triple with both
gaps correct this change agrees exactly with the target change.
The number of exceptions and the difference between the number
of runs and $J$ are $O(D_{\rm err})$. The same cancellation
applies to $Z_{\rm rem}$, an $O(t)$ contribution per emitted
pair depending only on the two neighbouring marker indicators.
A wrong run has at most $C_b |k_j-3|$ such pairs, and a correct
run contributes its exact target value. The dimer quadratic form
changes by at most $Ct N_2$, since
$\|S_2 v\|^2\le C\langle v,N_2v\rangle$. There is no cross term
between $S_2,S_3$ through $G$ by material order. Altogether the
loss after subtracting the exact shifted target density is at
most $Ct D_{\rm err}$ in these units.

## Controlling transitions between layouts

At order $\delta$, a term with an $S_2$ endpoint costs at most
$C\delta\sqrt{L\langle D_{\rm err}\rangle}$ in any normalized
state. The same bound holds for the $Y_1$ cross terms, for the
following reason. Decompose $Y_Q$ according to the first
separating move. A data walk has cyclic material distance one
between the heads, unchanged by $S$ and $G$. Thus it cannot
pair with $S_3$. A bridge has distance two. It can land high
only when there is a further marker on the other side of
the original triple, so only at runs of length at least four.
The sum of the lengths of such runs is at most $4D_{\rm err}$.
Each output of the one-step bridge has only boundedly many
possible inverse moves by inspecting the two head positions.
Thus the squared norm of this part on a vector $v$ is bounded
by $C\langle v,D_{\rm err}v\rangle$ before and after applying
$P S I_Q$. A single $D_1$ insertion cannot connect two $S_3$
ends by the same material-distance argument as in the reduction.
This proves that **all** remaining possible mask changes in (2)
cost at most
$$
 \epsilon\langle D_{\rm err}\rangle+C_\epsilon L\delta^2
$$
with any desired fixed $\epsilon>0$. Take it below half the
available spacing surplus. No bound on the density of defects
in a trial state was assumed.

The remaining term $S_3^\dagger G D_0 G S_3$ preserves each
mask, with a bounded contribution at each emitting junction.
When the two neighbouring cells are good, the
[one-turn formula](../d6_trimer_20261218/BAND.md) gives precisely
$t^2$ times the intercell spin hopping plus $O(t^4)$ there.
All omitted or exceptional junctions number $O(D_{\rm err})$
and cost at most $C\delta D_{\rm err}$ in (2). The physical weak
exchange on incorrect cells costs at most $C t^5 m$. On good
cells it is precisely the intracell spin term. Combining these
estimates proves (1) and its target compression.

The exceptional populations do not mix with those just treated
because the material count is conserved and equals the marker
count on neutral words. With fewer than six markers the source
norms in (2) are $O(1)$ by the bounded number of emission and
inverse positions, independently of $L$. The weak exchange is
$O(t^5 L)$. On the all-marker ring $Y_P=0$ and $\nu>0$.
Both cases have an extensive surplus at large length since
$a(t)/\tau\to-b\kappa/R<0$ for the strict selector slope $\kappa$.
This finishes the comparison.
