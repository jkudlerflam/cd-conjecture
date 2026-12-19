# All virtual nearest-neighbor moves at the equal unmixed cost

**[Computer-assisted proof.]** Use the four physical
letters and the high cost $D$ of [the two-way swap](README.md).
On sufficiently long rings take arbitrary translation-invariant
Hermitian nearest-neighbor sums in $U D+\sqrt U W+K$.
As in the [anisotropic test](../d4_crossings_20261219/GENERAL.md),
assume zero compression of $W$ to the high kernel
and trivial action of the finite operator on the
free bits at fixed groups in uniform words and on
long runs. Keep **all** allowed boundary labels
including off-diagonal elements. Then in the high
limit the only effects beyond an ordinary compressed
bond are endpoint prices and two-site run hops.
The following gives the complete allowed virtual
swap family. Both directions can contribute.

## Conditions

On a mixed bond let $C=Z\otimes X$, $P_\pm=(I\pm C)/2$.
Use the same coordinates for both group orders.
Write $M_g$ for the map from the two allowed labels
of $g\bar g$ to the whole reversed pair. Each such
map is zero or of the form
$$
 M_g=|m_g\rangle\langle p_g|,\qquad
   \|m_g\|=1,\quad p_g\in{\rm ran}\,P_- .
$$
Put $A=X\otimes I$, $B=I\otimes Z$. Then
$$
 \langle A\rangle_{m_g}=\langle B\rangle_{m_g}
       =\langle (3I-C)AB\rangle_{m_g}=0 .                    \tag{4}
$$
The two maps must agree by adjoint on the common
allowed block, $P_-M_{\bar g}=(P_- M_g)^\dagger$
in the indicated spaces. These conditions suffice.
One can fill out the remaining forbidden-to-forbidden
block arbitrarily with its adjoint and take $K=0$.

## Why other virtual terms reduce to a bond

The [group splitting](../d4_crossings_20261219/GENERAL.md#splitting-the-source)
still applies. It rules out the $AA$ to $BB$
group change, and the part preserving all groups
gives a direct bond on return. For the simultaneous
swap at a mixed bond on long runs, the inverse
depends on the exterior spins only through $Z$ on
the left and $X$ on the right. Indeed after the swap
the three tests involve just these exterior
observables. Thus a one-site group change might
have to cancel a field from the swap.

Use the [interfering one-site equations](../d4_crossings_20261219/CANCEL.md#three-necessary-equations)
at $z=0,d=1$, applying a Hadamard on group B
to obtain that convention. On an A run the last
free bit before AB can receive a Z term, and the
first free bit after BA can receive an X term.
Drop **all** equations testing these two fields
with arbitrary coefficients on the allowed boundary.
The uniform equations remain unchanged. In the
right-end residual project away the span of
$I\otimes Z\otimes E_{ij}$, and in the left-end
one the span of $E_{ij}\otimes X\otimes I$, for
label matrix units $E_{ij}$. This also eliminates
any joint exterior contribution after normalized
partial trace on the other side.

The [relaxed certificate](../d4_crossings_20261219/unmixed.py)
passes the [same positive quartic test](../d4_crossings_20261219/CANCEL.md#positive-quartic-certificate)
at 120 bits with every row error below $10^{-6}$.
It forces all sixteen quotient coordinates of
the A run to vanish. Exchanging A and B in the
original basis is an exact symmetry of the high
cost. Apply the same proof to the B run. Therefore
the entire one-site source on the high kernel is
$D L$ for a sum of site maps $L$. This step uses
the A and B tests separately, since after dropping
fields the purely forbidden rank argument alone
would require an extra justification.

The [cross-term reduction](../d4_crossings_20261219/GENERAL.md#off-diagonal-blocks-and-sufficiency)
applies with one modification. For the product of a
one-site change with a swap the inverse cancels as
before, but the reversed pair need not be wrong.
A single site map outside that pair cannot remove
**both** new central singletons, so the cross term
still reduces to a bond. After combining all direct
bonds, their fixed-group blocks on equal groups
are gradients plus constants by the uniform tests.
They cannot affect free bits at a boundary.

## Rank and the return table

For no contacts, number the four intermediate
sites so the central swapped pair is 2 and 3.
Write $L=Z_1 X_2,\ R=Z_3 X_4$ and $C=Z_2 X_3$.
The inverse of the three tests is
$$
       [(3I+L+C+R)/2]^{-1}
         =[(3I-C)(3I+LR)-4(L+R)]/8.
$$
This follows by multiplication. Both single-bit
coefficients and the joint one must vanish
separately on either long-run boundary. Thus
(4) holds as a matrix identity with $M_g^\dagger$
and $M_g$ in place of the bra and ket. If the
range $S$ had dimension two, $AS=BS=S^\perp$
would give $AB S=S$. This supplies an eigenvector
of $AB$ within $S$. Its last expectation in (4)
cannot vanish because $3I-C>0$. Hence the rank
is at most one.

At any boundary let $a,b$ indicate contacts to
the left and right as in the [single swap](README.md).
The same-bond negative return is
$$
 -|p_g\rangle\langle p_g|
       (c_{+,a+b}\|P_+m_g\|^2+c_{-,a+b}\|P_-m_g\|^2)
$$
with positive inverse coefficients

| sign | no contact | one contact | two contacts |
|---|---:|---:|---:|
| $+$ | $3/4$ | $7/11$ | $15/26$ |
| $-$ | $3/2$ | $43/33$ | $17/14$ |

For nonzero contact count use copies obtained by
applying $L^i R^j$ to a given middle parity $s$.
The contact and the middle parity distinguish the
two flags. The diagonal on copy $ij$ is
$1+[s=(-1)^{i+j}]+ai+bj$ and either flag flips
with coefficient $1/2$. The inverse entry at
$00$ gives the table. At two contacts different
input parities are orthogonal throughout. At
one contact they can connect only by flipping
the free-side flag. The two inverse entries for
this transition agree by reversing that flag
and transposing. The resulting term vanishes
by the corresponding single expectation in (4).
This proves data independence even at one contact.
## Moving the run

Different-bond returns have exactly the group rule
of [the first hop](README.md#proof). In its right
hop replace the tested input label $h_0$ by a
contraction with $\langle p_{\bar g}|$ and insert
$p_g$ at the new trailing boundary. The amplitude
for $(a,\widetilde b)$ in that rule is now
$$
 -\langle a,m_g,h_{1-b}|
             [(4I+\textstyle\sum_{i=1}^4 Z_i X_{i+1})/2]^{-1}
                         |h_a,m_{\bar g},\widetilde b\rangle.
$$
The two outer commuting signs again fix the output
labels. This formula includes zero maps by dropping
the hop. Together with the table and a direct bond
it accounts for every matrix element. In particular
(4) suffices for the stated fixed-group test.

## Verification

In [the crossings folder](../d4_crossings_20261219/README.md)
run `OPENBLAS_NUM_THREADS=1 python3 unmixed.py` with
NumPy, SciPy and python-flint 0.9.0, assertions on.
It takes a few seconds, with diagnostic rank 72.
Here run `python3 classes.py` with NumPy, under one
second. The [script](classes.py) verifies the table
in fractions, the three-test identity and all
contacted matrix elements before the source
contractions.

Codex GPT-6, 2026-12-19. No independent review.
